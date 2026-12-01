#include "PressureAssembler.hpp"

#include <polyfem/assembler/Mass.hpp>
#include <polyfem/utils/BoundarySampler.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polyfem/utils/MaybeParallelFor.hpp>
#include <ipc/utils/eigen_ext.hpp>
#include <polysolve/linear/Solver.hpp>

#include <polyfem/autogen/auto_p_bases.hpp>
#include <polyfem/io/Evaluator.hpp>

#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <unordered_set>

namespace polyfem
{
	using namespace polysolve;
	using namespace mesh;
	using namespace quadrature;
	using namespace utils;

	namespace assembler
	{
		namespace
		{
			class LocalThreadScalarStorage
			{
			public:
				double val;

				LocalThreadScalarStorage()
				{
					val = 0;
				}
			};

			class LocalThreadVecStorage
			{
			public:
				Eigen::MatrixXd vec;

				LocalThreadVecStorage(const int size)
				{
					vec.resize(size, 1);
					vec.setZero();
				}
			};

			class LocalThreadMatStorage
			{
			public:
				std::vector<Eigen::Triplet<double>> entries;
			};

			Eigen::Matrix3d wedge_product(const Eigen::Vector3d &a, const Eigen::Vector3d &b)
			{
				return a * b.transpose() - b * a.transpose();
			}

			void g_dual(const Eigen::Vector3d &g1, const Eigen::Vector3d &g2, Eigen::Vector3d &g1_up, Eigen::Vector3d &g2_up)
			{
				g1_up = (wedge_product(g1, g2) * g2) / (g1.dot(wedge_product(g1, g2) * g2));
				g2_up = (wedge_product(g2, g1) * g1) / (g2.dot(wedge_product(g2, g1) * g1));
			}
		} // namespace

		double PressureAssembler::compute_volume(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const QuadratureOrders &resolution,
			const double t,
			const bool multiply_pressure) const
		{
			double res = 0;

			auto storage = utils::create_thread_storage(LocalThreadScalarStorage());

			utils::maybe_parallel_for(local_boundary.size(), [&](int start, int end, int thread_id) {
				LocalThreadScalarStorage &local_storage = utils::get_local_thread_storage(storage, thread_id);

				Eigen::MatrixXd pressure_vals, g_3;
				ElementAssemblyValues vals;
				Eigen::MatrixXd points, uv, normals, deform_mat, trafo;
				Eigen::VectorXd weights;
				Eigen::VectorXi global_primitive_ids;
				for (int lb_id = start; lb_id < end; ++lb_id)
				{
					const auto &lb = local_boundary[lb_id];
					const int e = lb.element_id();
					const basis::ElementBases &gbs = gbases_[e];
					const basis::ElementBases &bs = bases_[e];

					for (int i = 0; i < lb.size(); ++i)
					{
						const int primitive_global_id = lb.global_primitive_id(i);
						const auto nodes = bs.local_nodes_for_primitive(primitive_global_id, mesh_);

						bool has_samples = utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights);
						if (mesh_.is_volume())
							weights /= 2 * mesh_.tri_area(primitive_global_id);
						else
							weights /= mesh_.edge_length(primitive_global_id);
						g_3.setZero(normals.rows(), normals.cols());

						if (!has_samples)
							continue;

						global_primitive_ids.setConstant(weights.size(), primitive_global_id);

						vals.compute(e, mesh_.is_volume(), points, bs, gbs);

						for (int n = 0; n < vals.jac_it.size(); ++n)
						{
							trafo = vals.jac_it[n].inverse();

							if (displacement.size() > 0)
							{
								assert(size_ == 2 || size_ == 3);
								deform_mat.resize(size_, size_);
								deform_mat.setZero();
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
									{
										for (int d = 0; d < size_; ++d)
										{
											deform_mat.row(d) += displacement(g.index * size_ + d) * b.grad.row(n);
										}
									}
								}

								trafo += deform_mat;
							}

							normals.row(n) = normals.row(n) * trafo.inverse();
							normals.row(n).normalize();

							if (mesh_.is_volume())
							{
								Eigen::Vector3d g1, g2, g3;
								auto endpoints = utils::BoundarySampler::tet_local_node_coordinates_from_face(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g2 = trafo * (endpoints.row(0) - endpoints.row(2)).transpose();
								if (lb[i] == 0)
									g1 *= -1;
								g3 = g1.cross(g2);
								g_3.row(n) = g3.transpose();
							}
							else
							{
								Eigen::Vector2d g1, g3;
								auto endpoints = utils::BoundarySampler::tri_local_node_coordinates_from_edge(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g3(0) = -g1(1);
								g3(1) = g1(0);
								g_3.row(n) = g3.transpose();
							}
						}

						if (multiply_pressure)
							problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
						else
							pressure_vals = Eigen::MatrixXd::Ones(weights.size(), 1);

						Eigen::MatrixXd u, grad_u;
						if (displacement.size() > 0)
							io::Evaluator::interpolate_at_local_vals(mesh_, problem_.is_scalar(), bases_, gbases_, e, points, displacement, u, grad_u);
						else
							u.setZero(weights.size(), size_);
						u += vals.val;

						for (long p = 0; p < weights.size(); ++p)
							for (int d = 0; d < size_; ++d)
								local_storage.val += pressure_vals(p) * g_3(p, d) * u(p, d) * weights(p);
					}
				}
			});

			for (const LocalThreadScalarStorage &local_storage : storage)
				res += local_storage.val;

			res *= 1. / size_;

			return res;
		}

		void PressureAssembler::compute_grad_volume(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			Eigen::VectorXd &grad,
			const double t,
			const bool multiply_pressure) const
		{
			grad.setZero(n_basis_ * size_);

			auto storage = utils::create_thread_storage(LocalThreadVecStorage(grad.size()));

			utils::maybe_parallel_for(local_boundary.size(), [&](int start, int end, int thread_id) {
				LocalThreadVecStorage &local_storage = utils::get_local_thread_storage(storage, thread_id);

				Eigen::MatrixXd pressure_vals, g_3;
				ElementAssemblyValues vals;
				Eigen::MatrixXd points, uv, normals, deform_mat, trafo;
				Eigen::VectorXd weights;
				Eigen::VectorXi global_primitive_ids;
				for (int lb_id = start; lb_id < end; ++lb_id)
				{
					const auto &lb = local_boundary[lb_id];
					const int e = lb.element_id();
					const basis::ElementBases &gbs = gbases_[e];
					const basis::ElementBases &bs = bases_[e];

					for (int i = 0; i < lb.size(); ++i)
					{
						const int primitive_global_id = lb.global_primitive_id(i);
						const auto nodes = bs.local_nodes_for_primitive(primitive_global_id, mesh_);

						bool has_samples = utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights);
						if (mesh_.is_volume())
							weights /= 2 * mesh_.tri_area(primitive_global_id);
						else
							weights /= mesh_.edge_length(primitive_global_id);
						g_3.setZero(normals.rows(), normals.cols());

						if (!has_samples)
							continue;

						global_primitive_ids.setConstant(weights.size(), primitive_global_id);

						vals.compute(e, mesh_.is_volume(), points, bs, gbs);
						for (int n = 0; n < vals.jac_it.size(); ++n)
						{
							trafo = vals.jac_it[n].inverse();

							if (displacement.size() > 0)
							{
								assert(size_ == 2 || size_ == 3);
								deform_mat.resize(size_, size_);
								deform_mat.setZero();
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
									{
										for (int d = 0; d < size_; ++d)
										{
											deform_mat.row(d) += displacement(g.index * size_ + d) * b.grad.row(n);
										}
									}
								}

								trafo += deform_mat;
							}

							normals.row(n) = normals.row(n) * trafo.inverse();
							normals.row(n).normalize();

							if (mesh_.is_volume())
							{
								Eigen::Vector3d g1, g2, g3;
								auto endpoints = utils::BoundarySampler::tet_local_node_coordinates_from_face(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g2 = trafo * (endpoints.row(0) - endpoints.row(2)).transpose();
								if (lb[i] == 0)
									g1 *= -1;
								g3 = g1.cross(g2);
								g_3.row(n) = g3.transpose();
							}
							else
							{
								Eigen::Vector2d g1, g3;
								auto endpoints = utils::BoundarySampler::tri_local_node_coordinates_from_edge(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g3(0) = -g1(1);
								g3(1) = g1(0);
								g_3.row(n) = g3.transpose();
							}
						}

						if (multiply_pressure)
							problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
						else
							pressure_vals = Eigen::MatrixXd::Ones(weights.size(), 1);

						for (long n = 0; n < nodes.size(); ++n)
						{
							const AssemblyValues &v = vals.basis_values[nodes(n)];
							for (int d = 0; d < size_; ++d)
							{
								for (size_t g = 0; g < v.global.size(); ++g)
								{
									const int g_index = v.global[g].index * size_ + d;
									const bool is_dof_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), g_index) != dirichlet_nodes.end();
									if (is_dof_dirichlet)
										continue;

									for (long p = 0; p < weights.size(); ++p)
									{
										local_storage.vec(g_index) += pressure_vals(p) * g_3(p, d) * v.val(p) * weights(p);
									}
								}
							}
						}
					}
				}
			});
			for (const LocalThreadVecStorage &local_storage : storage)
				grad += local_storage.vec;
		}

		void PressureAssembler::compute_grad_volume_id(
			const Eigen::MatrixXd &displacement,
			const int boundary_id,
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			Eigen::VectorXd &grad,
			const double t,
			const bool multiply_pressure) const
		{
			grad.setZero(n_basis_ * size_);

			auto storage = utils::create_thread_storage(LocalThreadVecStorage(grad.size()));

			utils::maybe_parallel_for(local_boundary.size(), [&](int start, int end, int thread_id) {
				LocalThreadVecStorage &local_storage = utils::get_local_thread_storage(storage, thread_id);

				Eigen::MatrixXd pressure_vals, g_3;
				ElementAssemblyValues vals;
				Eigen::MatrixXd points, uv, normals, deform_mat, trafo;
				Eigen::VectorXd weights;
				Eigen::VectorXi global_primitive_ids;
				for (int lb_id = start; lb_id < end; ++lb_id)
				{
					const auto &lb = local_boundary[lb_id];
					const int e = lb.element_id();
					const basis::ElementBases &gbs = gbases_[e];
					const basis::ElementBases &bs = bases_[e];

					for (int i = 0; i < lb.size(); ++i)
					{
						const int primitive_global_id = lb.global_primitive_id(i);
						const auto nodes = bs.local_nodes_for_primitive(primitive_global_id, mesh_);
						const int curr_boundary_id = mesh_.get_boundary_id(primitive_global_id);

						if (curr_boundary_id != boundary_id)
							continue;

						bool has_samples = utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights);
						if (mesh_.is_volume())
							weights /= 2 * mesh_.tri_area(primitive_global_id);
						else
							weights /= mesh_.edge_length(primitive_global_id);
						g_3.setZero(normals.rows(), normals.cols());

						if (!has_samples)
							continue;

						global_primitive_ids.setConstant(weights.size(), primitive_global_id);

						vals.compute(e, mesh_.is_volume(), points, bs, gbs);
						for (int n = 0; n < vals.jac_it.size(); ++n)
						{
							trafo = vals.jac_it[n].inverse();

							if (displacement.size() > 0)
							{
								assert(size_ == 2 || size_ == 3);
								deform_mat.resize(size_, size_);
								deform_mat.setZero();
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
									{
										for (int d = 0; d < size_; ++d)
										{
											deform_mat.row(d) += displacement(g.index * size_ + d) * b.grad.row(n);
										}
									}
								}

								trafo += deform_mat;
							}

							normals.row(n) = normals.row(n) * trafo.inverse();
							normals.row(n).normalize();

							if (mesh_.is_volume())
							{
								Eigen::Vector3d g1, g2, g3;
								auto endpoints = utils::BoundarySampler::tet_local_node_coordinates_from_face(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g2 = trafo * (endpoints.row(0) - endpoints.row(2)).transpose();
								if (lb[i] == 0)
									g1 *= -1;
								g3 = g1.cross(g2);
								g_3.row(n) = g3.transpose();
							}
							else
							{
								Eigen::Vector2d g1, g3;
								auto endpoints = utils::BoundarySampler::tri_local_node_coordinates_from_edge(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g3(0) = -g1(1);
								g3(1) = g1(0);
								g_3.row(n) = g3.transpose();
							}
						}

						if (multiply_pressure)
							problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
						else
							pressure_vals = Eigen::MatrixXd::Ones(weights.size(), 1);

						for (long n = 0; n < nodes.size(); ++n)
						{
							const AssemblyValues &v = vals.basis_values[nodes(n)];
							for (int d = 0; d < size_; ++d)
							{
								for (size_t g = 0; g < v.global.size(); ++g)
								{
									const int g_index = v.global[g].index * size_ + d;
									const bool is_dof_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), g_index) != dirichlet_nodes.end();
									if (is_dof_dirichlet)
										continue;

									for (long p = 0; p < weights.size(); ++p)
									{
										local_storage.vec(g_index) += pressure_vals(p) * g_3(p, d) * v.val(p) * weights(p);
									}
								}
							}
						}
					}
				}
			});
			for (const LocalThreadVecStorage &local_storage : storage)
				grad += local_storage.vec;
		}

		void PressureAssembler::compute_hess_volume_3d(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			StiffnessMatrix &hess,
			const double t,
			const bool multiply_pressure) const
		{
			hess.resize(n_basis_ * size_, n_basis_ * size_);

			auto storage = create_thread_storage(LocalThreadMatStorage());

			utils::maybe_parallel_for(local_boundary.size(), [&](int start, int end, int thread_id) {
				LocalThreadMatStorage &local_storage = utils::get_local_thread_storage(storage, thread_id);

				Eigen::MatrixXd pressure_vals, g_1, g_2, g_3, local_hessian;
				ElementAssemblyValues vals;
				Eigen::MatrixXd points, uv, normals, deform_mat, trafo;
				Eigen::VectorXd weights;
				Eigen::VectorXi global_primitive_ids;
				for (int lb_id = start; lb_id < end; ++lb_id)
				{
					const auto &lb = local_boundary[lb_id];
					const int e = lb.element_id();
					const basis::ElementBases &gbs = gbases_[e];
					const basis::ElementBases &bs = bases_[e];

					for (int i = 0; i < lb.size(); ++i)
					{
						const int primitive_global_id = lb.global_primitive_id(i);
						const auto nodes = bs.local_nodes_for_primitive(primitive_global_id, mesh_);

						bool has_samples = utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights);
						std::vector<Eigen::VectorXd> param_chain_rule;
						if (mesh_.is_volume())
						{
							weights /= 2 * mesh_.tri_area(primitive_global_id);
							g_1.setZero(normals.rows(), normals.cols());
							g_2.setZero(normals.rows(), normals.cols());
							g_3.setZero(normals.rows(), normals.cols());

							auto endpoints = utils::BoundarySampler::tet_local_node_coordinates_from_face(lb[i]);
							param_chain_rule = {(endpoints.row(0) - endpoints.row(1)).transpose(), (endpoints.row(0) - endpoints.row(2)).transpose()};
							if (lb[i] == 0)
								param_chain_rule[0] *= -1;
						}
						else
							assert(false);

						if (!has_samples)
							continue;

						global_primitive_ids.setConstant(weights.size(), primitive_global_id);

						vals.compute(e, mesh_.is_volume(), points, bs, gbs);
						for (int n = 0; n < vals.jac_it.size(); ++n)
						{
							trafo = vals.jac_it[n].inverse();

							if (displacement.size() > 0)
							{
								assert(size_ == 3);
								deform_mat.resize(size_, size_);
								deform_mat.setZero();
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
									{
										for (int d = 0; d < size_; ++d)
										{
											deform_mat.row(d) += displacement(g.index * size_ + d) * b.grad.row(n);
										}
									}
								}

								trafo += deform_mat;
							}

							normals.row(n) = normals.row(n) * trafo.inverse();
							normals.row(n).normalize();

							if (mesh_.is_volume())
							{
								Eigen::Vector3d g1, g2, g3;
								auto endpoints = utils::BoundarySampler::tet_local_node_coordinates_from_face(lb[i]);
								g1 = trafo * (endpoints.row(0) - endpoints.row(1)).transpose();
								g2 = trafo * (endpoints.row(0) - endpoints.row(2)).transpose();
								if (lb[i] == 0)
									g1 *= -1;
								g3 = g1.cross(g2);

								g_1.row(n) = g1.transpose();
								g_2.row(n) = g2.transpose();
								g_3.row(n) = g3.transpose();
							}
							else
								assert(false);
						}

						if (multiply_pressure)
							problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
						else
							pressure_vals = Eigen::MatrixXd::Ones(weights.size(), 1);

						local_hessian.setZero(vals.basis_values.size() * size_, vals.basis_values.size() * size_);

						for (long p = 0; p < weights.size(); ++p)
						{
							Eigen::Vector3d g_up_1, g_up_2;
							g_dual(g_1.row(p).transpose(), g_2.row(p).transpose(), g_up_1, g_up_2);
							std::vector<Eigen::MatrixXd> g_3_wedge_g_up = {wedge_product(g_3.row(p), g_up_1), wedge_product(g_3.row(p), g_up_2)};

							for (long ni = 0; ni < nodes.size(); ++ni)
							{
								const AssemblyValues &vi = vals.basis_values[nodes(ni)];
								for (int di = 0; di < size_; ++di)
								{
									const int gi_index = vi.global[0].index * size_ + di;
									const bool is_dof_i_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), gi_index) != dirichlet_nodes.end();
									if (is_dof_i_dirichlet)
										continue;

									Eigen::MatrixXd grad_phi_i;
									grad_phi_i.setZero(3, 3);
									grad_phi_i.row(di) = vi.grad.row(p);

									for (long nj = 0; nj < nodes.size(); ++nj)
									{
										const AssemblyValues &vj = vals.basis_values[nodes(nj)];
										for (int dj = 0; dj < size_; ++dj)
										{
											const int gj_index = vj.global[0].index * size_ + dj;
											const bool is_dof_j_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), gj_index) != dirichlet_nodes.end();
											if (is_dof_j_dirichlet)
												continue;

											Eigen::MatrixXd grad_phi_j;
											grad_phi_j.setZero(3, 3);
											grad_phi_j.row(dj) = vj.grad.row(p);

											double value = 0;
											for (int alpha = 0; alpha < size_ - 1; ++alpha)
											{
												auto a = vj.val(p) * g_3_wedge_g_up[alpha].row(di) * (grad_phi_i * param_chain_rule[alpha]);
												auto b = (g_3_wedge_g_up[alpha] * (grad_phi_j * param_chain_rule[alpha])).row(di) * vi.val(p);
												value += pressure_vals(p) * (a(0) + b(0)) * weights(p);
											}
											local_hessian(nodes(ni) * size_ + di, nodes(nj) * size_ + dj) += value;
										}
									}
								}
							}
						}

						for (long ni = 0; ni < nodes.size(); ++ni)
						{
							const AssemblyValues &vi = vals.basis_values[nodes(ni)];
							for (int di = 0; di < size_; ++di)
							{
								const int gi_index = vi.global[0].index * size_ + di;
								for (long nj = 0; nj < nodes.size(); ++nj)
								{
									const AssemblyValues &vj = vals.basis_values[nodes(nj)];
									for (int dj = 0; dj < size_; ++dj)
									{
										const int gj_index = vj.global[0].index * size_ + dj;

										local_storage.entries.push_back(Eigen::Triplet<double>(gi_index, gj_index, local_hessian(nodes(ni) * size_ + di, nodes(nj) * size_ + dj)));
									}
								}
							}
						}
					}
				}
			});

			std::vector<Eigen::Triplet<double>> all_entries;
			// Serially merge local storages
			for (LocalThreadMatStorage &local_storage : storage)
			{
				all_entries.insert(all_entries.end(), local_storage.entries.begin(), local_storage.entries.end());
			}

			hess.setFromTriplets(all_entries.begin(), all_entries.end());
		}

		void PressureAssembler::compute_hess_volume_2d(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			StiffnessMatrix &hess,
			const double t,
			const bool multiply_pressure) const
		{
			hess.resize(n_basis_ * size_, n_basis_ * size_);

			auto storage = create_thread_storage(LocalThreadMatStorage());

			utils::maybe_parallel_for(local_boundary.size(), [&](int start, int end, int thread_id) {
				LocalThreadMatStorage &local_storage = utils::get_local_thread_storage(storage, thread_id);

				Eigen::MatrixXd pressure_vals, g_3_grad, local_hessian;
				ElementAssemblyValues vals;
				Eigen::MatrixXd points, uv, normals, deform_mat, trafo;
				Eigen::VectorXd weights;
				Eigen::VectorXi global_primitive_ids;
				for (int lb_id = start; lb_id < end; ++lb_id)
				{
					const auto &lb = local_boundary[lb_id];
					const int e = lb.element_id();
					const basis::ElementBases &gbs = gbases_[e];
					const basis::ElementBases &bs = bases_[e];

					for (int i = 0; i < lb.size(); ++i)
					{
						const int primitive_global_id = lb.global_primitive_id(i);
						const auto nodes = bs.local_nodes_for_primitive(primitive_global_id, mesh_);

						bool has_samples = utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights);
						std::vector<Eigen::VectorXd> param_chain_rule;

						if (!has_samples)
							continue;

						if (mesh_.is_volume())
							assert(false);
						else
							weights /= mesh_.edge_length(primitive_global_id);

						global_primitive_ids.setConstant(weights.size(), primitive_global_id);

						vals.compute(e, mesh_.is_volume(), points, bs, gbs);
						g_3_grad.setZero(normals.rows(), size_ * vals.basis_values.size() * size_);

						for (int n = 0; n < vals.jac_it.size(); ++n)
						{
							trafo = vals.jac_it[n].inverse();

							if (displacement.size() > 0)
							{
								assert(size_ == 2);
								deform_mat.resize(size_, size_);
								deform_mat.setZero();
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
									{
										for (int d = 0; d < size_; ++d)
										{
											deform_mat.row(d) += displacement(g.index * size_ + d) * b.grad.row(n);
										}
									}
								}

								trafo += deform_mat;
							}

							normals.row(n) = normals.row(n) * trafo.inverse();
							normals.row(n).normalize();

							if (mesh_.is_volume())
								assert(false);
							else
							{
								Eigen::MatrixXd g_3_grad_local(size_, vals.basis_values.size() * size_);
								g_3_grad_local.setZero();
								auto endpoints = utils::BoundarySampler::tri_local_node_coordinates_from_edge(lb[i]);
								Eigen::VectorXd reference_normal = (endpoints.row(0) - endpoints.row(1)).transpose();
								int b_count = 0;
								for (const auto &b : vals.basis_values)
								{
									for (const auto &g : b.global)
										for (int d = 0; d < size_; ++d)
											for (int k = 0; k < size_; ++k)
												g_3_grad_local(1 - d, b_count * size_ + d) += b.grad(n, k) * reference_normal(k);
									++b_count;
								}
								g_3_grad_local.row(0) *= -1;

								for (int k = 0; k < size_; ++k)
									for (int l = 0; l < vals.basis_values.size() * size_; ++l)
										g_3_grad(n, k * (vals.basis_values.size() * size_) + l) = g_3_grad_local(k, l);
							}
						}

						if (multiply_pressure)
							problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
						else
							pressure_vals = Eigen::MatrixXd::Ones(weights.size(), 1);

						local_hessian.setZero(vals.basis_values.size() * size_, vals.basis_values.size() * size_);

						for (long p = 0; p < weights.size(); ++p)
						{
							for (long ni = 0; ni < nodes.size(); ++ni)
							{
								const AssemblyValues &vi = vals.basis_values[nodes(ni)];
								for (int di = 0; di < size_; ++di)
								{
									const int gi_index = vi.global[0].index * size_ + di;
									const bool is_dof_i_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), gi_index) != dirichlet_nodes.end();
									if (is_dof_i_dirichlet)
										continue;

									for (long nj = 0; nj < nodes.size(); ++nj)
									{
										const AssemblyValues &vj = vals.basis_values[nodes(nj)];
										for (int dj = 0; dj < size_; ++dj)
										{
											const int gj_index = vj.global[0].index * size_ + dj;
											const bool is_dof_j_dirichlet = std::find(dirichlet_nodes.begin(), dirichlet_nodes.end(), gj_index) != dirichlet_nodes.end();
											if (is_dof_j_dirichlet)
												continue;

											double value = pressure_vals(p) * g_3_grad(p, (di * vals.basis_values.size() * size_) + nodes(nj) * size_ + dj) * vi.val(p) * weights(p);
											local_hessian(nodes(ni) * size_ + di, nodes(nj) * size_ + dj) += value;
										}
									}
								}
							}
						}

						for (long ni = 0; ni < nodes.size(); ++ni)
						{
							const AssemblyValues &vi = vals.basis_values[nodes(ni)];
							for (int di = 0; di < size_; ++di)
							{
								const int gi_index = vi.global[0].index * size_ + di;
								for (long nj = 0; nj < nodes.size(); ++nj)
								{
									const AssemblyValues &vj = vals.basis_values[nodes(nj)];
									for (int dj = 0; dj < size_; ++dj)
									{
										const int gj_index = vj.global[0].index * size_ + dj;

										local_storage.entries.push_back(Eigen::Triplet<double>(gi_index, gj_index, local_hessian(nodes(ni) * size_ + di, nodes(nj) * size_ + dj)));
									}
								}
							}
						}
					}
				}
			});

			std::vector<Eigen::Triplet<double>> all_entries;
			// Serially merge local storages
			for (LocalThreadMatStorage &local_storage : storage)
			{
				all_entries.insert(all_entries.end(), local_storage.entries.begin(), local_storage.entries.end());
			}

			hess.setFromTriplets(all_entries.begin(), all_entries.end());
		}

		std::vector<PressurePatch> PressureAssembler::classify_patches(
			const std::vector<mesh::LocalBoundary> &local_boundary,
			const std::vector<int> &dirichlet_nodes) const
		{
			std::vector<PressurePatch> patches;

			// One entry per loaded face. A rim candidate ("entity") is an edge
			// of a triangle in 3D (key: sorted corner node pair) or an end
			// vertex of a segment in 2D (key: corner node, -1).
			using Key = std::pair<int, int>;
			std::vector<mesh::LocalBoundary> faces;
			std::map<Key, std::vector<int>> entity_faces;
			std::map<Key, std::set<int>> entity_nodes;
			bool unknown = false;

			const auto add_globals = [](const basis::Basis &b, std::set<int> &out) {
				for (const auto &g : b.global())
					out.insert(g.index);
			};

			for (const auto &lb : local_boundary)
			{
				const basis::ElementBases &bs = bases_[lb.element_id()];
				for (int i = 0; i < lb.size(); ++i)
				{
					const int face_id = faces.size();
					faces.emplace_back(lb.element_id(), lb.type());
					faces.back().add_boundary_primitive(lb.global_primitive_id(i), lb.local_primitive_id(i));

					if (!((lb.type() == BoundaryType::TRI_LINE) || (lb.type() == BoundaryType::TRI)))
					{
						unknown = true;
						continue;
					}

					const Eigen::VectorXi nodes = bs.local_nodes_for_primitive(lb.global_primitive_id(i), mesh_);
					const auto corner = [&](const Eigen::Index c) {
						const auto &g = bs.bases[nodes(c)].global();
						return g.size() == 1 ? g.front().index : -1;
					};

					if (size_ == 2)
					{
						// tri_edge_local_nodes orders the two endpoints around the edge-interior nodes.
						if (nodes.size() < 2 || corner(0) < 0 || corner(nodes.size() - 1) < 0)
						{
							unknown = true;
							continue;
						}
						for (const Eigen::Index c : {Eigen::Index(0), nodes.size() - 1})
						{
							const Key key{corner(c), -1};
							entity_faces[key].push_back(face_id);
							add_globals(bs.bases[nodes(c)], entity_nodes[key]);
						}
						continue;
					}

					// Triangle nodes: three corners, then the p - 1 nodes of edge k
					// (corners k and k + 1) for k = 0, 1, 2, then interior nodes.
					int p = 1;
					while (p < 32 && 3 + 3 * (p - 1) + std::max(0, (p - 1) * (p - 2) / 2) != nodes.size())
						++p;
					if (p == 32 || corner(0) < 0 || corner(1) < 0 || corner(2) < 0)
					{
						unknown = true;
						continue;
					}
					for (int k = 0; k < 3; ++k)
					{
						const int a = corner(k), b = corner((k + 1) % 3);
						const Key key{std::min(a, b), std::max(a, b)};
						entity_faces[key].push_back(face_id);
						std::set<int> &on_edge = entity_nodes[key];
						add_globals(bs.bases[nodes(k)], on_edge);
						add_globals(bs.bases[nodes((k + 1) % 3)], on_edge);
						for (int m = 0; m < p - 1; ++m)
							add_globals(bs.bases[nodes(3 + k * (p - 1) + m)], on_edge);
					}
				}
			}

			if (faces.empty())
				return patches;

			const auto ids_of = [&](const std::vector<mesh::LocalBoundary> &patch_faces) {
				std::set<int> ids;
				for (const auto &f : patch_faces)
					ids.insert(mesh_.get_boundary_id(f.global_primitive_id(0)));
				return std::vector<int>(ids.begin(), ids.end());
			};

			if (unknown)
			{
				PressurePatch patch;
				patch.closure = PressureClosure::Unknown;
				patch.boundary_ids = ids_of(faces);
				patch.faces = std::move(faces);
				patches.push_back(std::move(patch));
				return patches;
			}

			// Connected components: faces that share an edge (a vertex in 2D).
			std::vector<int> parent(faces.size());
			std::iota(parent.begin(), parent.end(), 0);
			const auto root = [&](int f) {
				while (parent[f] != f)
					f = parent[f] = parent[parent[f]];
				return f;
			};
			for (const auto &[key, fs] : entity_faces)
				for (size_t j = 1; j < fs.size(); ++j)
					parent[root(fs[j])] = root(fs[0]);

			std::map<int, int> component_of_root;
			for (int f = 0; f < faces.size(); ++f)
			{
				const int r = root(f);
				if (component_of_root.find(r) == component_of_root.end())
				{
					component_of_root[r] = patches.size();
					patches.emplace_back();
				}
				patches[component_of_root[r]].faces.push_back(faces[f]);
			}

			const std::unordered_set<int> dirichlet(dirichlet_nodes.begin(), dirichlet_nodes.end());
			std::vector<std::set<int>> rim_nodes(patches.size());
			for (const auto &[key, fs] : entity_faces)
			{
				const int c = component_of_root[root(fs[0])];
				if (fs.size() == 1)
				{
					++patches[c].n_rim_edges;
					rim_nodes[c].insert(entity_nodes[key].begin(), entity_nodes[key].end());
				}
				else if (fs.size() > 2)
					++patches[c].n_nonmanifold_edges;
			}

			for (size_t c = 0; c < patches.size(); ++c)
			{
				PressurePatch &patch = patches[c];
				for (const int node : rim_nodes[c])
					for (int d = 0; d < size_; ++d)
						if (dirichlet.find(node * size_ + d) == dirichlet.end())
							++patch.n_free_rim_dofs;

				if (patch.n_nonmanifold_edges > 0)
					patch.closure = PressureClosure::Open;
				else if (patch.n_rim_edges == 0)
					patch.closure = PressureClosure::Closed;
				else
					patch.closure = patch.n_free_rim_dofs == 0 ? PressureClosure::FixedRim : PressureClosure::Open;
				patch.boundary_ids = ids_of(patch.faces);
			}

			return patches;
		}

		PressureDistribution PressureAssembler::pressure_distribution(const PressurePatch &patch, const double t) const
		{
			// This finite sample is a diagnostic for spatial variation, not a proof of uniformity.
			const QuadratureOrders resolution{{5, 5}};
			double p_min = std::numeric_limits<double>::infinity();
			double p_max = -std::numeric_limits<double>::infinity();
			double p_abs = 0;

			ElementAssemblyValues vals;
			Eigen::MatrixXd points, uv, normals, pressure_vals;
			Eigen::VectorXd weights;
			Eigen::VectorXi global_primitive_ids;
			for (const auto &lb : patch.faces)
			{
				const int e = lb.element_id();
				for (int i = 0; i < lb.size(); ++i)
				{
					if (!utils::BoundarySampler::boundary_quadrature(lb, resolution, mesh_, i, false, uv, points, normals, weights) || weights.size() == 0)
						return PressureDistribution::Unknown;
					vals.compute(e, mesh_.is_volume(), points, bases_[e], gbases_[e]);
					global_primitive_ids.setConstant(weights.size(), lb.global_primitive_id(i));
					problem_.pressure_bc(mesh_, global_primitive_ids, uv, vals.val, normals, t, pressure_vals);
					if (pressure_vals.size() != weights.size() || !pressure_vals.allFinite())
						return PressureDistribution::Unknown;
					p_min = std::min(p_min, pressure_vals.minCoeff());
					p_max = std::max(p_max, pressure_vals.maxCoeff());
					p_abs = std::max(p_abs, pressure_vals.cwiseAbs().maxCoeff());
				}
			}

			if (!std::isfinite(p_min))
				return PressureDistribution::Unknown;
			if (p_abs == 0)
				return PressureDistribution::Zero;
			return (p_max - p_min <= 1e-12 * p_abs) ? PressureDistribution::Uniform : PressureDistribution::NonUniform;
		}

		bool PressureAssembler::is_conservative(const PressurePatch &patch, const double t) const
		{
			const PressureDistribution distribution = pressure_distribution(patch, t);
			if (distribution == PressureDistribution::Zero)
				return true;
			return distribution == PressureDistribution::Uniform
				   && (patch.closure == PressureClosure::Closed || patch.closure == PressureClosure::FixedRim);
		}

		bool PressureAssembler::is_pressure_boundary_conservative(const double t) const
		{
			for (const PressurePatch &patch : pressure_boundary_patches_)
				if (!is_conservative(patch, t))
					return false;
			return true;
		}

		namespace
		{
			std::string describe_patch(const PressurePatch &patch, const int index, const int count)
			{
				std::string ids;
				for (const int id : patch.boundary_ids)
					ids += (ids.empty() ? "" : ", ") + std::to_string(id);
				return fmt::format("component {} of {} (surface ids {}; {} faces)", index + 1, count, ids, patch.faces.size());
			}

			std::string describe_closure(const PressurePatch &patch)
			{
				if (patch.closure == PressureClosure::Unknown)
					return "its surface or basis connectivity could not be classified";
				if (patch.n_nonmanifold_edges > 0)
					return fmt::format("{} of its edges are shared by more than two loaded faces", patch.n_nonmanifold_edges);
				return fmt::format("its rim ({} edges) has {} displacement DOFs that are not Dirichlet", patch.n_rim_edges, patch.n_free_rim_dofs);
			}
		} // namespace

		bool PressureAssembler::report_nonconservative_pressure(const double t) const
		{
			if (nonconservative_reported_)
				return false;

			std::string reasons;
			for (size_t c = 0; c < pressure_boundary_patches_.size(); ++c)
			{
				const PressurePatch &patch = pressure_boundary_patches_[c];
				const PressureDistribution distribution = pressure_distribution(patch, t);
				if (distribution == PressureDistribution::Zero)
					continue;
				const bool closed = patch.closure == PressureClosure::Closed || patch.closure == PressureClosure::FixedRim;
				if (closed && distribution == PressureDistribution::Uniform)
					continue;

				std::string reason = closed ? "" : describe_closure(patch);
				if (distribution == PressureDistribution::NonUniform || distribution == PressureDistribution::Unknown)
				{
					if (!reason.empty())
						reason += ", and ";
					reason += distribution == PressureDistribution::NonUniform ? "the sampled pressure is spatially varying" : "its pressure distribution could not be classified";
				}
				reasons += (reasons.empty() ? "" : "; ") + describe_patch(patch, c, pressure_boundary_patches_.size()) + ": " + reason;
			}
			if (reasons.empty())
				return false;

			logger().warn(
				"Pressure boundary load may be nonconservative at t = {}: {}. The scalar pressure energy may not be a potential "
				"of the applied follower force, and the pressure tangent may be unsymmetric. Reported once.",
				t, reasons);
			nonconservative_reported_ = true;
			return true;
		}

		PressureAssembler::PressureAssembler(const Assembler &assembler, const Mesh &mesh, const Obstacle &obstacle,
											 const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
											 const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
											 const std::vector<int> &dirichlet_nodes,
											 const std::vector<int> &primitive_to_nodes,
											 const std::vector<int> &node_to_primitives,
											 const int n_basis, const int size,
											 const std::vector<basis::ElementBases> &bases, const std::vector<basis::ElementBases> &gbases,
											 const Problem &problem)
			: assembler_(assembler),
			  mesh_(mesh),
			  obstacle_(obstacle),
			  n_basis_(n_basis),
			  size_(size),
			  bases_(bases),
			  gbases_(gbases),
			  problem_(problem),
			  primitive_to_nodes_(primitive_to_nodes),
			  node_to_primitives_(node_to_primitives)
		{
			// TODO: fix me hardcoded resolution
			const QuadratureOrders resolution{{5, 5}};
			for (const auto &v : local_pressure_cavity)
				starting_volumes_[v.first] = compute_volume(Eigen::VectorXd(), v.second, resolution, 0, false);

			// Whether the pressure load has a potential also depends on the
			// pressure at each time; report_nonconservative_pressure checks that.
			pressure_boundary_patches_ = classify_patches(local_pressure_boundary, dirichlet_nodes);

			for (const auto &[id, cavity] : local_pressure_cavity)
			{
				const std::vector<PressurePatch> patches = classify_patches(cavity, dirichlet_nodes);
				for (size_t c = 0; c < patches.size(); ++c)
					if (patches[c].closure == PressureClosure::Open || patches[c].closure == PressureClosure::Unknown)
						logger().warn(
							"Pressure cavity {} has unverified closure in {}: {}. The cavity volume, "
							"pressure and energy assume a closed surface.",
							id, describe_patch(patches[c], c, patches.size()), describe_closure(patches[c]));
			}

			cavity_thermodynamics_ = std::make_unique<AdiabaticProcess>();
			// cavity_thermodynamics_ = std::make_unique<IsothermalProcess>();
		}

		double PressureAssembler::compute_cavity_energy(
			const Eigen::MatrixXd &displacement,
			const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
			const QuadratureOrders &resolution,
			const double t) const
		{
			double energy_ = 0;
			for (const auto &v : local_pressure_cavity)
			{
				const double start_pressure = problem_.pressure_cavity_bc(v.first, t);
				const double start_volume = starting_volumes_.at(v.first);
				const double curr_volume = compute_volume(displacement, v.second, resolution, t, false);

				energy_ += cavity_thermodynamics_->energy(-start_pressure, -start_volume, -curr_volume);
			}
			return energy_;
		}

		void PressureAssembler::compute_cavity_energy_grad(
			const Eigen::MatrixXd &displacement,
			const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			const double t,
			Eigen::VectorXd &grad) const
		{
			grad.setZero(displacement.size());
			for (const auto &v : local_pressure_cavity)
			{
				double start_pressure = problem_.pressure_cavity_bc(v.first, t);
				double start_volume = starting_volumes_.at(v.first);
				double curr_volume = compute_volume(displacement, v.second, resolution, t, false);
				Eigen::VectorXd g;

				compute_grad_volume(displacement, v.second, dirichlet_nodes, resolution, g, t, false);

				double p = -cavity_thermodynamics_->pressure(
					-start_pressure, -start_volume, -curr_volume);

				grad += p * g;
			}
		}

		void PressureAssembler::compute_cavity_energy_hess(
			const Eigen::MatrixXd &displacement,
			const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			const double t,
			const bool project_to_psd,
			StiffnessMatrix &hess) const
		{
			if (project_to_psd && (local_pressure_cavity.size() > 0))
			{
				log_and_throw_error("Cannot project caivity pressure to PSD!");
			}

			hess.resize(displacement.size(), displacement.size());
			for (const auto &v : local_pressure_cavity)
			{
				double start_pressure = problem_.pressure_cavity_bc(v.first, t);
				double start_volume = starting_volumes_.at(v.first);
				double curr_volume = compute_volume(displacement, v.second, resolution, t, false);
				Eigen::VectorXd g;
				StiffnessMatrix h;

				compute_grad_volume(displacement, v.second, dirichlet_nodes, resolution, g, t, false);
				if (size_ == 2)
					compute_hess_volume_2d(displacement, v.second, dirichlet_nodes, resolution, h, t, false);
				else if (size_ == 3)
					compute_hess_volume_3d(displacement, v.second, dirichlet_nodes, resolution, h, t, false);

				double p = -cavity_thermodynamics_->pressure(
					-start_pressure, -start_volume, -curr_volume);
				double dp_dv = cavity_thermodynamics_->first_derivative(
					-start_pressure, -start_volume, -curr_volume);

				hess += p * h;
				hess += dp_dv * (g * g.transpose()).sparseView();
			}
		}

		double PressureAssembler::compute_energy(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
			const QuadratureOrders &resolution,
			const double t) const
		{
			return compute_volume(displacement, local_pressure_boundary, resolution, t, true);
		}

		void PressureAssembler::compute_energy_grad(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			const double t,
			Eigen::VectorXd &grad) const
		{
			compute_grad_volume(displacement, local_pressure_boundary, dirichlet_nodes, resolution, grad, t, true);
		}

		void PressureAssembler::compute_energy_hess(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			const double t,
			const bool project_to_psd,
			StiffnessMatrix &hess) const
		{
			if (size_ == 2)
				compute_hess_volume_2d(displacement, local_pressure_boundary, dirichlet_nodes, resolution, hess, t, true);
			else if (size_ == 3)
				compute_hess_volume_3d(displacement, local_pressure_boundary, dirichlet_nodes, resolution, hess, t, true);
		}

		void PressureAssembler::compute_force_jacobian(
			const Eigen::MatrixXd &displacement,
			const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
			const std::vector<int> &dirichlet_nodes,
			const QuadratureOrders &resolution,
			const double t,
			const int n_vertices,
			StiffnessMatrix &hess) const
		{
			compute_energy_hess(displacement, local_pressure_boundary, dirichlet_nodes, resolution, t, false, hess);
		}

	} // namespace assembler
} // namespace polyfem
