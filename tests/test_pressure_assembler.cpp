////////////////////////////////////////////////////////////////////////////////
#include <polyfem/State.hpp>
#include "PressureTestUtils.hpp"
#include "VarFormTestAccess.hpp"

#include <polyfem/assembler/PressureAssembler.hpp>
#include <polyfem/utils/Logger.hpp>

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <array>
#include <functional>
#include <memory>
#include <string>
////////////////////////////////////////////////////////////////////////////////

using namespace polyfem;
namespace tp = polyfem::test::pressure;

// Follower pressure on P2 tetrahedra of straight (P1 geometry) meshes. The
// expected values are written before the first run:
//
// * Force. PressureAssembler::compute_energy_grad is the follower force
//   f_i = int p(X) N_i (x_xi cross x_eta). On the free DOFs it must equal an
//   independent quadrature of that integral. With an explicit order-8 rule
//   both integrate the degree-4 (uniform p) or degree-5 (p linear in X)
//   integrand exactly, so they agree to roundoff: 1e-10 of the largest entry.
// * Tangent. The force is exactly quadratic in the displacement (the area
//   vector is the cross product of two affine functions of it), so a central
//   difference of the gradient has no truncation error. Free-by-free block:
//   1e-7 of the largest entry, with step 1e-6 on a unit box.
// * Energy. compute_energy is a potential of the force only for uniform
//   pressure on a closed or fixed-rim patch. That case is asserted (central
//   difference, step 1e-5, cubic energy: 1e-6 of the largest gradient entry);
//   the free-rim cases only record their mismatch and the tangent asymmetry.

namespace
{
	const double box_top = 0.5;
	const double box_tol = 1e-9;

	// Smooth finite displacement of the unit box, strains of order 10-20%.
	Eigen::Vector3d displacement_field(const Eigen::Vector3d &X)
	{
		const double x = X.x(), y = X.y(), z = X.z();
		return Eigen::Vector3d(
			0.12 * x * z + 0.05 * std::sin(2 * y) - 0.03 * x * y,
			-0.10 * y + 0.06 * x * x + 0.04 * z,
			0.15 * z * x - 0.08 * y * z + 0.05 * x * y);
	}

	double uniform_pressure(const Eigen::Vector3d &) { return 1000; }
	double linear_pressure(const Eigen::Vector3d &X) { return 1000 + 800 * X.x() - 500 * X.y(); }

	/// A P2 State on [0,1] x [0,1] x [0,0.5] (3 x 3 x 1 cubes) with a pressure
	/// on surface 2: the top face, or every face when @p closed.
	struct PressureBox
	{
		tp::ScratchDirectory scratch;
		std::unique_ptr<State> state;
		std::shared_ptr<varform::ElasticVarForm> form;

		PressureBox(const std::string &tag, const std::string &pressure, const bool closed = false)
			: scratch(tag)
		{
			const auto &dir = scratch.path;
			const auto mesh = tp::write_box_mesh(dir / "box.msh", {{3, 3, 1}}, Eigen::Vector3d::Zero(), Eigen::Vector3d(1, 1, box_top));

			json selection = 2;
			if (!closed)
				selection = json::array({
					{{"id", 1}, {"box", {{-1, -1, -1}, {2, 2, 1e-6}}}},
					{{"id", 2}, {"box", {{-1, -1, box_top - 1e-6}, {2, 2, 1}}}},
				});
			json args = {
				{"geometry", json::array({{{"mesh", mesh.string()}, {"surface_selection", selection}}})},
				{"space", {{"discr_order", 2}}},
				{"materials", {{"type", "NeoHookean"}, {"E", 1e4}, {"nu", 0.3}, {"rho", 1000.0}}},
				{"boundary_conditions", {{"rhs", {0, 0, 0}}, {"pressure_boundary", json::array({{{"id", 2}, {"value", pressure}}})}}},
				{"output", {{"log", {{"level", "warning"}}}}},
			};
			if (!closed)
				args["boundary_conditions"]["dirichlet_boundary"] = json::array({{{"id", 1}, {"value", {0, 0, 0}}}});

			state = std::make_unique<State>();
			state->init(args, true);
			state->set_max_threads(1);
			state->load_mesh();
			form = std::dynamic_pointer_cast<varform::ElasticVarForm>(state->variational_formulation);
			REQUIRE(form);
			test::VarFormTestAccess::prepare(*form);
		}

		test::ElasticFormDebugData data() const { return test::VarFormTestAccess::elastic_form_data(*form); }
	};

	bool on_side(const Eigen::Vector3d &X)
	{
		return X.x() < box_tol || X.x() > 1 - box_tol || X.y() < box_tol || X.y() > 1 - box_tol;
	}
	bool on_top(const Eigen::Vector3d &X) { return X.z() > box_top - box_tol; }
	bool on_bottom(const Eigen::Vector3d &X) { return X.z() < box_tol; }

	Eigen::VectorXd nodal_displacement(const Eigen::MatrixXd &positions)
	{
		Eigen::VectorXd u(3 * positions.rows());
		for (int i = 0; i < positions.rows(); ++i)
			u.segment<3>(3 * i) = displacement_field(positions.row(i).transpose());
		return u;
	}

	std::vector<int> free_dofs(const int ndof, const std::vector<int> &dirichlet)
	{
		std::vector<bool> fixed(ndof, false);
		for (const int d : dirichlet)
			fixed[d] = true;
		std::vector<int> free;
		for (int d = 0; d < ndof; ++d)
			if (!fixed[d])
				free.push_back(d);
		return free;
	}

	double max_abs_on(const Eigen::VectorXd &v, const std::vector<int> &dofs)
	{
		double m = 0;
		for (const int d : dofs)
			m = std::max(m, std::abs(v[d]));
		return m;
	}

	void check_force_tangent_energy(const std::string &label, PressureBox &box, const bool fixed_rim,
									const std::function<double(const Eigen::Vector3d &)> &p, const bool conservative)
	{
		CAPTURE(label);
		const auto data = box.data();
		const int n_bases = data.space.n_bases;
		const int ndof = 3 * n_bases;
		const auto &loaded = data.boundary.local_pressure_boundary;
		REQUIRE(!loaded.empty());

		const Eigen::MatrixXd positions = tp::node_positions(data.bases, n_bases);
		const std::vector<int> dirichlet = tp::dofs_of(tp::nodes_where(positions, [&](const Eigen::Vector3d &X) {
			return on_bottom(X) || (fixed_rim && on_side(X));
		}));
		const std::vector<int> free = free_dofs(ndof, dirichlet);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, loaded, dirichlet);

		const Eigen::VectorXd u = nodal_displacement(positions);
		const double t = 1;
		const QuadratureOrders exact{{8, 8}};

		// Force against the independent quadrature, on free DOFs.
		Eigen::VectorXd g;
		assembler->compute_energy_grad(u, loaded, dirichlet, exact, t, g);
		const Eigen::VectorXd f = tp::independent_pressure_force(data.mesh, data.bases, loaded, u, p, n_bases);
		const double f_max = f.cwiseAbs().maxCoeff();
		REQUIRE(f_max > 0);
		double force_error = 0;
		for (const int d : free)
			force_error = std::max(force_error, std::abs(g[d] - f[d]));
		CHECK(force_error <= 1e-10 * f_max);

		// Recorded, not asserted: the same comparison at the production
		// boundary order the pressure form uses.
		Eigen::VectorXd g_production;
		assembler->compute_energy_grad(u, loaded, dirichlet, data.boundary_samples, t, g_production);
		double production_error = 0;
		for (const int d : free)
			production_error = std::max(production_error, std::abs(g_production[d] - f[d]));

		// Tangent against a central difference of the gradient, free-by-free.
		StiffnessMatrix hess;
		assembler->compute_energy_hess(u, loaded, dirichlet, exact, t, false, hess);
		const Eigen::MatrixXd H = Eigen::MatrixXd(hess);
		const int nf = free.size();
		Eigen::MatrixXd H_ff(nf, nf), H_fd(nf, nf);
		const double h = 1e-6;
		for (int j = 0; j < nf; ++j)
		{
			Eigen::VectorXd up = u, um = u, gp, gm;
			up[free[j]] += h;
			um[free[j]] -= h;
			assembler->compute_energy_grad(up, loaded, dirichlet, exact, t, gp);
			assembler->compute_energy_grad(um, loaded, dirichlet, exact, t, gm);
			for (int i = 0; i < nf; ++i)
			{
				H_ff(i, j) = H(free[i], free[j]);
				H_fd(i, j) = (gp[free[i]] - gm[free[i]]) / (2 * h);
			}
		}
		const double H_max = H_ff.cwiseAbs().maxCoeff();
		REQUIRE(H_max > 0);
		const double tangent_error = (H_ff - H_fd).cwiseAbs().maxCoeff();
		CHECK(tangent_error <= 1e-7 * H_max);
		const double asymmetry = (H_ff - H_ff.transpose()).norm() / H_ff.norm();

		// Energy against the gradient, free DOFs.
		const double he = 1e-5;
		double energy_error = 0;
		for (const int d : free)
		{
			Eigen::VectorXd up = u, um = u;
			up[d] += he;
			um[d] -= he;
			const double fd = (assembler->compute_energy(up, loaded, exact, t) - assembler->compute_energy(um, loaded, exact, t)) / (2 * he);
			energy_error = std::max(energy_error, std::abs(g[d] - fd));
		}
		const double g_free_max = max_abs_on(g, free);
		if (conservative)
			CHECK(energy_error <= 1e-6 * g_free_max);

		std::cout << std::setprecision(6) << "[pressure_assembler] " << label
				  << ": free DOFs " << nf << "/" << ndof
				  << ", force error " << force_error / f_max
				  << ", production order " << data.boundary_samples[0] << " force error " << production_error / f_max
				  << ", tangent error " << tangent_error / H_max
				  << ", tangent asymmetry " << asymmetry
				  << ", energy-gradient mismatch " << energy_error / g_free_max
				  << (conservative ? " (asserted)" : " (recorded)") << std::endl;
	}
} // namespace

TEST_CASE("pressure assembler force and tangent on a P2 box", "[pressure_form][pressure_assembler]")
{
	logger().set_level(spdlog::level::warn);
	SECTION("fixed rim, uniform pressure")
	{
		PressureBox box("pressure-fixed-uniform", "1000");
		check_force_tangent_energy("fixed rim, uniform p", box, true, uniform_pressure, true);
	}
	SECTION("free rim, uniform pressure")
	{
		PressureBox box("pressure-free-uniform", "1000");
		check_force_tangent_energy("free rim, uniform p", box, false, uniform_pressure, false);
	}
	SECTION("free rim, pressure linear in X")
	{
		PressureBox box("pressure-free-linear", "1000 + 800 * x - 500 * y");
		check_force_tangent_energy("free rim, linear p", box, false, linear_pressure, false);
	}
}

// End to end: the free-rim block of v_follower_check (rollers on x = -0.01,
// y = -0.01 and z = 0; uniform pressure on the top face only, -3000 Pa
// ramped over t in [0, 0.5]; NeoHookean E = 15 kPa, nu = 0.49) on a coarser
// mesh, solved with an exact LU solve and the residual line search. The
// state is homogeneous, so every mesh represents it exactly. Expected values
// (written before the run, from v_analytic.py): follower lambda_t =
// 1.112929019225237, lambda_z = 0.8034340269738784, to 2e-5; the dead-load
// lambda_z = 0.8344576417958149 must be excluded.
TEST_CASE("free-rim follower pressure block matches the analytic follower state", "[pressure_form][pressure_follower]")
{
	logger().set_level(spdlog::level::warn);
	const tp::ScratchDirectory scratch("pressure-follower-block");
	const auto &dir = scratch.path;
	const auto mesh = tp::write_box_mesh(dir / "block.msh", {{2, 2, 1}}, Eigen::Vector3d(-0.01, -0.01, 0), Eigen::Vector3d(0.01, 0.01, 0.01));
	const double e = 1e-6;
	const auto sel = [](const int id, const std::array<double, 3> &lo, const std::array<double, 3> &hi) {
		return json{{"id", id}, {"box", {lo, hi}}};
	};
	json args = {
		{"geometry", json::array({{{"mesh", mesh.string()}, {"surface_selection", json::array({
																					  sel(1, {{-1, -1, -1}}, {{1, 1, e}}),
																					  sel(2, {{-1, -1, 0.01 - e}}, {{1, 1, 1}}),
																					  sel(4, {{-1, -1, -1}}, {{-0.01 + e, 1, 1}}),
																					  sel(5, {{-1, -1, -1}}, {{1, -0.01 + e, 1}}),
																				  })}}})},
		{"space", {{"discr_order", 2}}},
		{"materials", {{"type", "NeoHookean"}, {"E", 15000.0}, {"nu", 0.49}, {"rho", 1000.0}}},
		{"time", {{"quasistatic", true}, {"dt", 0.05}, {"time_steps", 12}}},
		{"boundary_conditions", {
									{"rhs", {0, 0, 0}},
									{"dirichlet_boundary", json::array({
															   {{"id", 1}, {"value", {0, 0, 0}}, {"dimension", {false, false, true}}},
															   {{"id", 4}, {"value", {0, 0, 0}}, {"dimension", {true, false, false}}},
															   {{"id", 5}, {"value", {0, 0, 0}}, {"dimension", {false, true, false}}},
														   })},
									{"pressure_boundary", json::array({{{"id", 2}, {"value", "-3000 * min(t / 0.5, 1.0)"}}})},
								}},
		{"solver", {{"linear", {{"solver", "Eigen::SparseLU"}}}, {"nonlinear", {{"line_search", {{"method", "ResidualBacktracking"}}}}}, {"max_threads", 1}}},
		{"output", {{"directory", (dir / "output").string()}, {"log", {{"level", "warning"}}}}},
	};

	auto state = std::make_unique<State>();
	state->init(args, true);
	state->set_max_threads(1);
	state->load_mesh();
	auto *form = dynamic_cast<varform::NonlinearElasticTransientVarForm *>(state->variational_formulation.get());
	REQUIRE(form != nullptr);
	test::VarFormTestAccess::prepare(*form);

	Eigen::MatrixXd sol;
	test::VarFormTestAccess::begin_transient_run(*form, sol, {});
	for (int t = 1; t <= 12; ++t)
	{
		CAPTURE(t);
		REQUIRE_NOTHROW(test::VarFormTestAccess::solve_transient_step(*form, t, sol, {}));
		test::VarFormTestAccess::advance_transient_step(*form, t, sol);
	}
	test::VarFormTestAccess::end_transient_run(*form);

	const auto data = test::VarFormTestAccess::elastic_form_data(*form);
	const Eigen::MatrixXd X = tp::node_positions(data.bases, data.space.n_bases);
	Eigen::MatrixXd x = X;
	for (int i = 0; i < X.rows(); ++i)
		x.row(i) += sol.col(0).segment<3>(3 * i).transpose();
	const Eigen::Vector3d extent = (x.colwise().maxCoeff() - x.colwise().minCoeff()).transpose();
	const double lambda_x = extent.x() / 0.02, lambda_y = extent.y() / 0.02, lambda_z = extent.z() / 0.01;

	std::cout << std::setprecision(17) << "[pressure_follower] lambda_x " << lambda_x << " lambda_y " << lambda_y
			  << " lambda_z " << lambda_z << " solution fnv1a " << std::hex << tp::fnv1a(sol.col(0)) << std::dec << std::endl;
	CHECK(std::abs(lambda_x - 1.112929019225237) <= 2e-5);
	CHECK(std::abs(lambda_y - 1.112929019225237) <= 2e-5);
	CHECK(std::abs(lambda_z - 0.8034340269738784) <= 2e-5);
	CHECK(std::abs(lambda_z - 0.8344576417958149) > 1e-2);
}

// Classification of the loaded surface (expected values written before the
// first run). A patch is fixed-rim only if every displacement DOF of every
// node on every rim edge, mid-edge nodes included, is Dirichlet; closed if no
// edge is a rim edge. The load is conservative when the pressure is zero, or
// uniform on a closed or fixed-rim patch. The 3 x 3 top face has 12 rim
// edges, 12 rim vertex nodes and 12 rim mid-edge nodes.
namespace
{
	bool is_lattice(const double v) { return std::abs(3 * v - std::round(3 * v)) < 1e-9; }
	bool on_top_rim(const Eigen::Vector3d &X) { return on_top(X) && on_side(X); }
	bool is_vertex_node(const Eigen::Vector3d &X) { return is_lattice(X.x()) && is_lattice(X.y()); }

	std::vector<int> top_rim_dofs(const Eigen::MatrixXd &positions, const std::array<bool, 3> &components, const std::function<bool(const Eigen::Vector3d &)> &which)
	{
		return tp::dofs_of(tp::nodes_where(positions, [&](const Eigen::Vector3d &X) { return on_top_rim(X) && which(X); }), components);
	}

	const std::array<bool, 3> all_components{{true, true, true}};
} // namespace

TEST_CASE("pressure patch classification", "[pressure_form][pressure_closure]")
{
	logger().set_level(spdlog::level::warn);
	using assembler::PressureClosure;
	using assembler::PressureDistribution;
	const auto any = [](const Eigen::Vector3d &) { return true; };

	SECTION("rim fixed in x only is open")
	{
		PressureBox box("pressure-class-x-only", "1000");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		const auto dirichlet = top_rim_dofs(positions, {{true, false, false}}, any);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::Open);
		CHECK(patches[0].n_free_rim_dofs == 2 * 24);
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("two loops with only the outer one fixed is open")
	{
		PressureBox box("pressure-class-annulus", "1000");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		// The top face without its central square: outer loop 12 edges, inner loop 4.
		std::vector<mesh::LocalBoundary> annulus;
		for (const auto &lb : data.boundary.local_pressure_boundary)
			for (int i = 0; i < lb.size(); ++i)
			{
				const auto c = data.mesh.face_barycenter(lb.global_primitive_id(i));
				if (c(0) > 1. / 3 && c(0) < 2. / 3 && c(1) > 1. / 3 && c(1) < 2. / 3)
					continue;
				annulus.emplace_back(lb.element_id(), lb.type());
				annulus.back().add_boundary_primitive(lb.global_primitive_id(i), lb.local_primitive_id(i));
			}
		REQUIRE(annulus.size() == 16);
		const auto dirichlet = top_rim_dofs(positions, all_components, any);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, annulus, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::Open);
		CHECK(patches[0].n_rim_edges == 16);
		CHECK(patches[0].n_free_rim_dofs == 3 * 8);
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("corner nodes fixed with free mid-edge nodes is open")
	{
		PressureBox box("pressure-class-corners", "1000");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		const auto dirichlet = top_rim_dofs(positions, all_components, is_vertex_node);
		REQUIRE(dirichlet.size() == 3 * 12);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::Open);
		CHECK(patches[0].n_free_rim_dofs == 3 * 12);
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("non-uniform pressure on a fixed rim is not conservative")
	{
		PressureBox box("pressure-class-linear", "1000 + 800 * x - 500 * y");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		const auto dirichlet = top_rim_dofs(positions, all_components, any);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::FixedRim);
		CHECK(assembler->pressure_distribution(patches[0], 1.0) == PressureDistribution::NonUniform);
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("control: uniform pressure on a fully fixed rim is conservative")
	{
		PressureBox box("pressure-class-fixed", "1000");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		const auto dirichlet = top_rim_dofs(positions, all_components, any);
		REQUIRE(dirichlet.size() == 3 * 24);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::FixedRim);
		CHECK(assembler->pressure_distribution(patches[0], 1.0) == PressureDistribution::Uniform);
		CHECK(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("control: a closed surface is closed")
	{
		PressureBox box("pressure-class-closed", "1000", true);
		const auto data = box.data();
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, {});
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::Closed);
		CHECK(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("control: a free rim is open")
	{
		PressureBox box("pressure-class-free", "1000");
		const auto data = box.data();
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, data.boundary.boundary_nodes);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(patches[0].closure == PressureClosure::Open);
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(1.0));
	}

	SECTION("zero pressure is conservative, and the message is logged once")
	{
		PressureBox box("pressure-class-ramp", "t * (1000 + 800 * x - 500 * y)");
		const auto data = box.data();
		const Eigen::MatrixXd positions = tp::node_positions(data.bases, data.space.n_bases);
		const auto dirichlet = top_rim_dofs(positions, all_components, any);
		const auto assembler = test::VarFormTestAccess::build_pressure_assembler(*box.form, data.boundary.local_pressure_boundary, dirichlet);
		const auto &patches = assembler->pressure_boundary_patches();
		REQUIRE(patches.size() == 1);
		CHECK(assembler->pressure_distribution(patches[0], 0.0) == PressureDistribution::Zero);
		CHECK(assembler->is_pressure_boundary_conservative(0.0));
		CHECK_FALSE(assembler->is_pressure_boundary_conservative(0.5));
		CHECK_FALSE(assembler->report_nonconservative_pressure(0.0));
		CHECK(assembler->report_nonconservative_pressure(0.5));
		CHECK_FALSE(assembler->report_nonconservative_pressure(1.0));
	}
}
