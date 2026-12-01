#pragma once

#include <polyfem/assembler/Assembler.hpp>
#include <polyfem/mesh/Obstacle.hpp>

#include <polyfem/assembler/Problem.hpp>
#include <polyfem/assembler/MatParams.hpp>
#include <polyfem/mesh/LocalBoundary.hpp>

#include <set>

namespace polyfem
{
	namespace assembler
	{
		class ThermodynamicProcess
		{
		public:
			ThermodynamicProcess() {}
			virtual ~ThermodynamicProcess() {};
			virtual double pressure(const double start_pressure, const double v0, const double v1) const { return 0; }
			virtual double first_derivative(const double start_pressure, const double v0, const double v1) const { return 0; }
			virtual double second_derivative(const double start_pressure, const double v0, const double v1) const { return 0; }
			virtual double energy(const double start_pressure, const double v0, const double v1) const { return 0; }

		protected:
			const double atmospheric = 101.3e3;
		};

		class IsothermalProcess : public ThermodynamicProcess
		{
		public:
			virtual double pressure(const double start_pressure, const double v0, const double v1) const override
			{
				return ((start_pressure + atmospheric) * v0) / v1 - atmospheric;
			}

			virtual double first_derivative(const double start_pressure, const double v0, const double v1) const override
			{
				return -((start_pressure + atmospheric) * v0) / (v1 * v1);
			}

			virtual double second_derivative(const double start_pressure, const double v0, const double v1) const override
			{
				return 2 * ((start_pressure + atmospheric) * v0) / (v1 * v1 * v1);
			}

			virtual double energy(const double start_pressure, const double v0, const double v1) const override { return (start_pressure + atmospheric) * v0 * std::log(v1) - atmospheric * v1; }
		};

		class AdiabaticProcess : public ThermodynamicProcess
		{
		public:
			virtual double pressure(const double start_pressure, const double v0, const double v1) const override
			{
				return ((start_pressure + atmospheric) * std::pow(v0 / v1, gamma_)) - atmospheric;
			}

			virtual double first_derivative(const double start_pressure, const double v0, const double v1) const override
			{
				return -gamma_ * (start_pressure + atmospheric) * std::pow(v0 / v1, gamma_) / v1;
			}

			virtual double second_derivative(const double start_pressure, const double v0, const double v1) const override
			{
				return gamma_ * (1 + gamma_) * (start_pressure + atmospheric) * std::pow(v0 / v1, gamma_) / v1 / v1;
			}

			virtual double energy(const double start_pressure, const double v0, const double v1) const override { return (start_pressure + atmospheric) * std::pow(v0, gamma_) * (std::pow(v1, 1. - gamma_)) / (1. - gamma_) - atmospheric * v1; }

		private:
			const double gamma_ = 1.4;
		};

		/// Geometric class of one connected component of a loaded surface.
		enum class PressureClosure
		{
			Closed,   ///< every edge is shared by exactly two loaded faces
			FixedRim, ///< every displacement DOF of every rim node is Dirichlet
			Open,     ///< a rim DOF is free, or an edge is shared by more than two loaded faces
			Unknown   ///< surface type or basis connectivity could not be classified
		};

		/// Sampled spatial distribution of the pressure over a component at one time.
		enum class PressureDistribution
		{
			Zero,
			Uniform,
			NonUniform,
			Unknown
		};

		/// One connected component (faces joined through shared edges) of a
		/// loaded surface. Its class does not depend on time.
		struct PressurePatch
		{
			PressureClosure closure = PressureClosure::Unknown;
			std::vector<mesh::LocalBoundary> faces; ///< one entry per loaded face
			std::vector<int> boundary_ids;          ///< sorted surface ids of the faces
			int n_rim_edges = 0;                    ///< edges (vertices in 2D) of exactly one loaded face
			int n_nonmanifold_edges = 0;            ///< edges of more than two loaded faces
			int n_free_rim_dofs = 0;                ///< displacement DOFs of rim nodes that are not Dirichlet
		};

		// computes the rhs of a problem by \int \phi rho rhs
		class PressureAssembler
		{
		public:
			// initialization with assembler factory mesh
			// size of the problem, bases
			// and solver used internally
			PressureAssembler(const Assembler &assembler, const mesh::Mesh &mesh, const mesh::Obstacle &obstacle,
							  const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
							  const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
							  const std::vector<int> &dirichlet_nodes,
							  const std::vector<int> &primitive_to_nodes, const std::vector<int> &node_to_primitives,
							  const int n_basis, const int size,
							  const std::vector<basis::ElementBases> &bases, const std::vector<basis::ElementBases> &gbases, const Problem &problem);

			double compute_energy(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
				const QuadratureOrders &resolution,
				const double t) const;
			void compute_energy_grad(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				const double t,
				Eigen::VectorXd &grad) const;
			void compute_energy_hess(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				const double t,
				const bool project_to_psd,
				StiffnessMatrix &hess) const;

			double compute_cavity_energy(
				const Eigen::MatrixXd &displacement,
				const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
				const QuadratureOrders &resolution,
				const double t) const;
			void compute_cavity_energy_grad(
				const Eigen::MatrixXd &displacement,
				const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				const double t,
				Eigen::VectorXd &grad) const;
			void compute_cavity_energy_hess(
				const Eigen::MatrixXd &displacement,
				const std::unordered_map<int, std::vector<mesh::LocalBoundary>> &local_pressure_cavity,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				const double t,
				const bool project_to_psd,
				StiffnessMatrix &hess) const;

			void compute_force_jacobian(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_pressure_boundary,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				const double t,
				const int n_vertices,
				StiffnessMatrix &hess) const;

			/// Split a loaded surface into connected components and classify each
			/// one. A rim node includes the higher-order nodes on rim edges.
			std::vector<PressurePatch> classify_patches(
				const std::vector<mesh::LocalBoundary> &local_boundary,
				const std::vector<int> &dirichlet_nodes) const;
			/// Pressure distribution over @p patch at time @p t.
			PressureDistribution pressure_distribution(const PressurePatch &patch, const double t) const;
			/// Whether @p patch passes the sufficient potential check at time @p t:
			/// zero pressure, or uniform pressure on a closed or fixed-rim patch.
			bool is_conservative(const PressurePatch &patch, const double t) const;

			/// Components of the pressure boundary, classified at construction.
			const std::vector<PressurePatch> &pressure_boundary_patches() const { return pressure_boundary_patches_; }
			/// Whether every component of the pressure boundary is conservative at @p t.
			bool is_pressure_boundary_conservative(const double t) const;
			/// Log once, the first time the pressure boundary does not pass the potential check.
			/// @return Whether this call logged the message.
			bool report_nonconservative_pressure(const double t) const;

			inline const Problem &problem() const { return problem_; }
			inline const mesh::Mesh &mesh() const { return mesh_; }
			inline const std::vector<basis::ElementBases> &bases() const { return bases_; }
			inline const std::vector<basis::ElementBases> &gbases() const { return gbases_; }
			inline const Assembler &assembler() const { return assembler_; }

			void compute_grad_volume_id(const Eigen::MatrixXd &displacement,
										const int boundary_id,
										const std::vector<mesh::LocalBoundary> &local_boundary,
										const std::vector<int> &dirichlet_nodes,
										const QuadratureOrders &resolution,
										Eigen::VectorXd &grad,
										const double t = 0,
										const bool multiply_pressure = false) const;

		private:
			double compute_volume(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_boundary,
				const QuadratureOrders &resolution,
				const double t = 0,
				const bool multiply_pressure = false) const;
			void compute_grad_volume(const Eigen::MatrixXd &displacement,
									 const std::vector<mesh::LocalBoundary> &local_boundary,
									 const std::vector<int> &dirichlet_nodes,
									 const QuadratureOrders &resolution,
									 Eigen::VectorXd &grad,
									 const double t = 0,
									 const bool multiply_pressure = false) const;
			void compute_hess_volume_3d(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_boundary,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				StiffnessMatrix &hess,
				const double t = 0,
				const bool multiply_pressure = false) const;
			void compute_hess_volume_2d(
				const Eigen::MatrixXd &displacement,
				const std::vector<mesh::LocalBoundary> &local_boundary,
				const std::vector<int> &dirichlet_nodes,
				const QuadratureOrders &resolution,
				StiffnessMatrix &hess,
				const double t = 0,
				const bool multiply_pressure = false) const;

		private:
			const Assembler &assembler_;
			const mesh::Mesh &mesh_;
			const mesh::Obstacle &obstacle_;
			const int n_basis_;
			const int size_;
			const std::vector<basis::ElementBases> &bases_;
			const std::vector<basis::ElementBases> &gbases_;
			const Problem &problem_;

			std::unordered_map<int, double> starting_volumes_;
			std::unique_ptr<ThermodynamicProcess> cavity_thermodynamics_;

			const std::vector<int> primitive_to_nodes_;
			const std::vector<int> node_to_primitives_;
			std::set<int> relevant_pressure_nodes_;

			std::vector<PressurePatch> pressure_boundary_patches_;
			mutable bool nonconservative_reported_ = false;
		};
	} // namespace assembler
} // namespace polyfem
