////////////////////////////////////////////////////////////////////////////////
#include <polyfem/State.hpp>
#include "PressureTestUtils.hpp"
#include "VarFormTestAccess.hpp"

#include <polyfem/utils/Logger.hpp>

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
////////////////////////////////////////////////////////////////////////////////

using namespace polyfem;
namespace tp = polyfem::test::pressure;

// The exported "pressure_forces" field (ElasticVarForm::nodal_output_force).
// Block [-0.01, 0.01]^2 x [0, 0.01], P2, bottom face fixed in every
// component; pressure on the face x = 0.01, whose bottom edge nodes are
// Dirichlet. Expected values are written before the first run.

namespace
{
	const double half = 0.01, height = 0.01;

	struct ExportBlock
	{
		tp::ScratchDirectory scratch;
		std::unique_ptr<State> state;
		varform::NonlinearElasticTransientVarForm *form = nullptr;
		Eigen::MatrixXd sol;

		explicit ExportBlock(const std::string &tag, const std::string &pressure)
			: scratch(tag)
		{
			const auto &dir = scratch.path;
			const auto mesh = tp::write_box_mesh(dir / "block.msh", {{2, 2, 1}}, Eigen::Vector3d(-half, -half, 0), Eigen::Vector3d(half, half, height));
			const double e = 1e-6;
			json args = {
				{"geometry", json::array({{{"mesh", mesh.string()}, {"surface_selection", json::array({
																							  {{"id", 1}, {"box", {{-1, -1, -1}, {1, 1, e}}}},
																							  {{"id", 3}, {"box", {{half - e, -1, -1}, {1, 1, 1}}}},
																						  })}}})},
				{"space", {{"discr_order", 2}}},
				{"materials", {{"type", "NeoHookean"}, {"E", 15000.0}, {"nu", 0.3}, {"rho", 1000.0}}},
				{"time", {{"quasistatic", true}, {"dt", 0.1}, {"time_steps", 2}}},
				{"boundary_conditions", {
											{"rhs", {0, 0, 0}},
											{"dirichlet_boundary", json::array({{{"id", 1}, {"value", {0, 0, 0}}}})},
											{"pressure_boundary", json::array({{{"id", 3}, {"value", pressure}}})},
										}},
				{"solver", {{"max_threads", 1}}},
				{"output", {{"directory", (dir / "output").string()}, {"log", {{"level", "warning"}}}}},
			};
			state = std::make_unique<State>();
			state->init(args, true);
			state->set_max_threads(1);
			state->load_mesh();
			form = dynamic_cast<varform::NonlinearElasticTransientVarForm *>(state->variational_formulation.get());
			REQUIRE(form != nullptr);
			test::VarFormTestAccess::prepare(*form);
			// Initial frame: the exported state the first output describes.
			test::VarFormTestAccess::begin_transient_run(*form, sol, {});
		}

		~ExportBlock()
		{
			if (form)
				test::VarFormTestAccess::end_transient_run(*form);
		}
	};

	Eigen::Vector3d nodal_sum(const Eigen::VectorXd &f)
	{
		Eigen::Vector3d s = Eigen::Vector3d::Zero();
		for (Eigen::Index i = 0; i < f.size() / 3; ++i)
			s += f.segment<3>(3 * i);
		return s;
	}
} // namespace

// F-2. The exported pressure force is the whole applied load: its nodal sum
// equals int p n da, including the share on Dirichlet nodes, which the
// solve leaves out. Undeformed: p * area * e_x = -3000 * 2e-4 = -0.6 N in x.
// Deformed by a smooth field: every nodal entry and the sum equal the
// independent quadrature (the production order 5 integrates the degree-4
// integrand of a uniform pressure exactly), to 1e-10 relative.
TEST_CASE("exported pressure forces include the load on Dirichlet nodes", "[pressure_form][pressure_export]")
{
	logger().set_level(spdlog::level::warn);
	ExportBlock block("pressure-export-dirichlet", "-3000");
	const auto data = test::VarFormTestAccess::elastic_form_data(*block.form);
	const int n_bases = data.space.n_bases;
	const Eigen::MatrixXd X = tp::node_positions(data.bases, n_bases);

	// The premise: the loaded face has nodes on the fixed bottom edge.
	const auto shared = tp::nodes_where(X, [](const Eigen::Vector3d &p) { return p.x() > half - 1e-9 && p.z() < 1e-9; });
	REQUIRE(shared.size() == 5);

	const Eigen::VectorXd f0 = test::VarFormTestAccess::exported_nodal_force(*block.form, "pressure", block.sol.col(0), 0.0);
	const Eigen::Vector3d s0 = nodal_sum(f0);
	const Eigen::Vector3d expected0(-3000 * (2 * half) * height, 0, 0);
	std::cout << std::setprecision(17) << "[pressure_export] undeformed sum " << s0.transpose()
			  << " expected " << expected0.transpose() << std::endl;
	CHECK((s0 - expected0).cwiseAbs().maxCoeff() <= 1e-10 * 0.6);

	Eigen::VectorXd u(3 * n_bases);
	for (int i = 0; i < n_bases; ++i)
	{
		const double x = (X(i, 0) + half) / (2 * half), y = (X(i, 1) + half) / (2 * half), z = X(i, 2) / height;
		u.segment<3>(3 * i) = height * Eigen::Vector3d(0.12 * x * z + 0.05 * std::sin(2 * y), -0.10 * y * z + 0.06 * x * z, 0.15 * z * x - 0.08 * y * z);
	}
	const Eigen::VectorXd fu = test::VarFormTestAccess::exported_nodal_force(*block.form, "pressure", u, 0.0);
	const Eigen::VectorXd expected_u = tp::independent_pressure_force(
		data.mesh, data.bases, data.boundary.local_pressure_boundary, u, [](const Eigen::Vector3d &) { return -3000.0; }, n_bases);
	const double scale = expected_u.cwiseAbs().maxCoeff();
	std::cout << "[pressure_export] deformed sum " << nodal_sum(fu).transpose()
			  << " expected " << nodal_sum(expected_u).transpose()
			  << ", largest nodal difference " << (fu - expected_u).cwiseAbs().maxCoeff() / scale << " relative" << std::endl;
	CHECK((nodal_sum(fu) - nodal_sum(expected_u)).cwiseAbs().maxCoeff() <= 1e-10 * nodal_sum(expected_u).norm());
	CHECK((fu - expected_u).cwiseAbs().maxCoeff() <= 1e-10 * scale);
}

// F-3. With a pressure ramp p0 * t, the exported pressure force of the
// initial frame (t = 0) is exactly zero; on the base it carries the load of
// the first step (t = dt).
TEST_CASE("the initial frame exports the pressure load of its own time", "[pressure_form][pressure_export]")
{
	logger().set_level(spdlog::level::warn);
	ExportBlock block("pressure-export-initial", "-3000 * t");
	const Eigen::VectorXd f0 = test::VarFormTestAccess::exported_nodal_force(*block.form, "pressure", block.sol.col(0), 0.0);
	std::cout << std::setprecision(17) << "[pressure_export] initial frame: largest exported pressure force "
			  << f0.cwiseAbs().maxCoeff() << ", sum " << nodal_sum(f0).transpose() << std::endl;
	CHECK(f0.cwiseAbs().maxCoeff() == 0);
}
