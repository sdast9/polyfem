#include <polyfem/State.hpp>
#include <polyfem/solver/forms/PressureForm.hpp>
#include "VarFormTestAccess.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>

using namespace polyfem;

TEST_CASE("Quadratic planar pressure uses segment endpoints for its rim", "[pressure_form][pressure_classification]")
{
	const json args = {
		{"geometry", json::array({{{"mesh", "unused.msh"}}})},
		{"space", {{"discr_order", 2}}},
		{"materials", {{"type", "NeoHookean"}, {"E", 10000}, {"nu", 0.3}, {"rho", 1000}}},
		{"contact", {{"enabled", false}}},
		{"time", {{"dt", 0.5}, {"tend", 1.0}}},
		{"boundary_conditions", {{"pressure_boundary", json::array({{{"id", 7}, {"value", "12*t"}}})}}},
	};
	State state;
	state.init(args, true);
	state.set_max_threads(1);
	Eigen::MatrixXd points(3, 2);
	points << 0., 0., 1., 0., 0., 1.;
	Eigen::MatrixXi cells(1, 3);
	cells << 0, 1, 2;
	state.set_mesh(points, cells);
	auto &formulation = dynamic_cast<varform::ElasticVarForm &>(*state.variational_formulation);
	auto &mesh = const_cast<mesh::Mesh &>(test::VarFormTestAccess::mesh(formulation));
	mesh.set_boundary_ids(std::vector<int>(mesh.n_boundary_elements(), 7));
	test::VarFormTestAccess::prepare(formulation);
	const auto data = test::VarFormTestAccess::elastic_form_data(formulation);
	const auto pressure = test::VarFormTestAccess::build_pressure_assembler(formulation);

	const auto &patches = pressure->pressure_boundary_patches();
	REQUIRE(patches.size() == 1);
	const auto &closed = patches.front();
	REQUIRE(closed.faces.size() == 3);
	CHECK(closed.closure == assembler::PressureClosure::Closed);
	CHECK(closed.n_rim_edges == 0);
	CHECK(pressure->pressure_distribution(closed, 0.) == assembler::PressureDistribution::Zero);
	CHECK(pressure->pressure_distribution(closed, 0.5) == assembler::PressureDistribution::Uniform);
	CHECK(pressure->is_pressure_boundary_conservative(0.5));
	CHECK_FALSE(pressure->report_nonconservative_pressure(0.5));

	// Clamp the endpoints of the horizontal segment, leaving its midpoint
	// free. The rim of this one-dimensional patch consists only of its endpoints.
	std::vector<mesh::LocalBoundary> bottom;
	for (const auto &edge : closed.faces)
	{
		const int primitive = edge.global_primitive_id(0);
		if (mesh.point(mesh.edge_vertex(primitive, 0)).y() == 0.
			&& mesh.point(mesh.edge_vertex(primitive, 1)).y() == 0.)
			bottom.push_back(edge);
	}
	REQUIRE(bottom.size() == 1);
	std::vector<int> fixed_x, fixed_xy;
	Eigen::VectorXd u = Eigen::VectorXd::Zero(data.space.ndof());
	Eigen::VectorXd stretch_x = u;
	Eigen::VectorXd stretch_y = u;
	for (const auto &basis : data.bases.front().bases)
	{
		REQUIRE(basis.global().size() == 1);
		const auto &node = basis.global().front();
		if (node.node.y() == 0. && (node.node.x() == 0. || node.node.x() == 1.))
		{
			fixed_x.push_back(2 * node.index);
			fixed_xy.push_back(2 * node.index);
			fixed_xy.push_back(2 * node.index + 1);
		}
		stretch_x(2 * node.index) = node.node.x();
		stretch_y(2 * node.index + 1) = node.node.y();
	}
	REQUIRE(fixed_xy.size() == 4);
	const auto tangential_rim = pressure->classify_patches(bottom, fixed_x);
	REQUIRE(tangential_rim.size() == 1);
	CHECK(tangential_rim.front().closure == assembler::PressureClosure::Open);
	CHECK(tangential_rim.front().n_rim_edges == 2);
	CHECK(tangential_rim.front().n_free_rim_dofs == 2);
	CHECK(pressure->is_conservative(tangential_rim.front(), 0.));
	CHECK_FALSE(pressure->is_conservative(tangential_rim.front(), 0.5));
	const auto fixed_rim = pressure->classify_patches(bottom, fixed_xy);
	REQUIRE(fixed_rim.size() == 1);
	CHECK(fixed_rim.front().closure == assembler::PressureClosure::FixedRim);
	CHECK(fixed_rim.front().n_free_rim_dofs == 0);
	CHECK(pressure->is_conservative(fixed_rim.front(), 0.5));

	// At t=0.5 the pressure is +6 Pa (outward). Per unit thickness the
	// pressure form is -p A with A=(1+0.2)(1-0.1)/2 for the imposed stretch.
	// Its cross derivative in the two stretch amplitudes is -p/2.
	u = 0.2 * stretch_x - 0.1 * stretch_y;
	solver::PressureForm form(data.space.ndof(), data.boundary.local_pressure_boundary,
							  data.boundary.local_pressure_cavity, data.boundary.boundary_nodes,
							  {{5, 5}}, *pressure, true);
	form.update_quantities(0.5, u);
	CHECK(form.value(u) == Catch::Approx(-3.24).margin(1e-12));
	Eigen::VectorXd gradient;
	form.first_derivative(u, gradient);
	CHECK(gradient.dot(stretch_x) == Catch::Approx(-2.7).margin(1e-12));
	CHECK(gradient.dot(stretch_y) == Catch::Approx(-3.6).margin(1e-12));
	StiffnessMatrix tangent;
	form.second_derivative(u, tangent);
	CHECK(stretch_x.dot(tangent * stretch_y) == Catch::Approx(-3.).margin(1e-12));
	CHECK(stretch_y.dot(tangent * stretch_x) == Catch::Approx(-3.).margin(1e-12));
}
