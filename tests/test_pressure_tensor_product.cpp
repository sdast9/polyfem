#include <polyfem/State.hpp>
#include <polyfem/assembler/PressureAssembler.hpp>
#include "PressureTestUtils.hpp"
#include "VarFormTestAccess.hpp"

#include <catch2/catch_test_macros.hpp>
#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <set>

using namespace polyfem;

namespace
{
	using Face = std::array<int, 4>;
	using Boundary = std::vector<mesh::LocalBoundary>;

	// Outward cycles in the input mesh, independent of the solver's local
	// face numbers, basis numbering, boundary sampler and rest area.
	constexpr std::array<Face, 6> faces = {{{{0, 4, 7, 3}}, {{1, 2, 6, 5}}, {{0, 1, 5, 4}}, {{3, 7, 6, 2}}, {{0, 3, 2, 1}}, {{4, 5, 6, 7}}}};

	Eigen::VectorXd reference_force(
		const Eigen::MatrixXd &x, const Face &face, const std::array<int, 8> &ids, const double pressure)
	{
		// Bilinear shape functions and their two derivatives on [-1,1]^2.
		Eigen::VectorXd force = Eigen::VectorXd::Zero(24);
		const double q = 1 / std::sqrt(3.);
		const int sx[] = {-1, 1, 1, -1}, sy[] = {-1, -1, 1, 1};
		for (double r : {-q, q})
			for (double s : {-q, q})
			{
				Eigen::Vector3d dr = Eigen::Vector3d::Zero(), ds = Eigen::Vector3d::Zero();
				for (int a = 0; a < 4; ++a)
				{
					dr += 0.25 * sx[a] * (1 + sy[a] * s) * x.row(face[a]).transpose();
					ds += 0.25 * sy[a] * (1 + sx[a] * r) * x.row(face[a]).transpose();
				}
				for (int a = 0; a < 4; ++a)
					force.segment<3>(3 * ids[face[a]]) += pressure * 0.25 * (1 + sx[a] * r) * (1 + sy[a] * s) * dr.cross(ds);
			}
		return force;
	}

	void setup(State &state, const Eigen::MatrixXd &points, const int order, const double pressure)
	{
		const json args = {
			{"geometry", json::array({{{"mesh", "unused.msh"}}})},
			{"space", {{"discr_order", order}}},
			{"materials", {{"type", "NeoHookean"}, {"E", 1000}, {"nu", 0.3}, {"rho", 1.}}},
			{"contact", {{"enabled", false}}},
			{"boundary_conditions", {{"pressure_boundary", json::array({{{"id", 7}, {"value", pressure}}})}}}};
		state.init(args, true);
		state.set_max_threads(1);
		Eigen::MatrixXi cells(1, points.rows());
		for (int i = 0; i < points.rows(); ++i)
			cells(0, i) = i;
		state.set_mesh(points, cells);
		auto &form = dynamic_cast<varform::ElasticVarForm &>(*state.variational_formulation);
		auto &mesh = const_cast<mesh::Mesh &>(test::VarFormTestAccess::mesh(form));
		mesh.set_boundary_ids(std::vector<int>(mesh.n_boundary_elements(), 7));
		test::VarFormTestAccess::prepare(form);
	}
} // namespace

TEST_CASE("Brick pressure follows all six deformed faces and their derivatives", "[pressure_form][pressure_brick]")
{
	const double p = -2.3;
	Eigen::MatrixXd X(8, 3);
	X << 0, 0, 0, 2, 0, 0, 2, 1, 0, 0, 1, 0,
		0, 0, 1.5, 2, 0, 1.5, 2.1, 0.9, 1.8, 0, 1, 1.5;
	State state;
	setup(state, X, 1, p);
	auto &form = dynamic_cast<varform::ElasticVarForm &>(*state.variational_formulation);
	const auto data = test::VarFormTestAccess::elastic_form_data(form);
	const auto pressure = test::VarFormTestAccess::build_pressure_assembler(form);
	const auto &patches = pressure->pressure_boundary_patches();
	REQUIRE(patches.size() == 1);
	REQUIRE(patches[0].closure == assembler::PressureClosure::Closed);
	REQUIRE(patches[0].faces.size() == 6);
	CHECK(pressure->is_pressure_boundary_conservative(1.));
	REQUIRE(data.space.n_bases == 8);
	const auto positions = test::pressure::node_positions(data.bases, 8);
	std::array<int, 8> ids;
	for (int i = 0; i < 8; ++i)
	{
		Eigen::Index k;
		REQUIRE((positions.rowwise() - X.row(i)).rowwise().norm().minCoeff(&k) < 1e-12);
		ids[i] = int(k);
	}
	const Eigen::Matrix3d rotation = Eigen::AngleAxisd(0.73, Eigen::Vector3d(1, -2, 3).normalized()).toRotationMatrix();
	Eigen::MatrixXd x = X;
	x.row(0) += Eigen::RowVector3d(0.13, 0.04, -0.02);
	x.row(5) += Eigen::RowVector3d(-0.1, -0.06, 0.11);
	x = (x * rotation.transpose()).eval().rowwise() + Eigen::RowVector3d(0.8, 3.1, -2.2);
	Eigen::VectorXd u(24);
	for (int i = 0; i < 8; ++i)
		u.segment<3>(3 * ids[i]) = (x.row(i) - X.row(i)).transpose();

	const QuadratureOrders rule{{4, 4}};
	const auto force = [&](const Eigen::VectorXd &v, const Boundary &boundary, const std::vector<int> &fixed) {
		Eigen::VectorXd g;
		pressure->compute_energy_grad(v, boundary, fixed, rule, 1., g);
		return g;
	};
	const double h = 1e-6;
	std::set<int> covered;
	Eigen::VectorXd total = Eigen::VectorXd::Zero(24);
	for (const auto &f : patches[0].faces)
	{
		const Boundary part{f};
		const auto &basis = data.bases[f.element_id()];
		const auto nodes = basis.local_nodes_for_primitive(f.global_primitive_id(0), data.mesh);
		std::set<int> actual;
		for (int k : nodes)
			actual.insert(basis.bases[k].global().front().index);
		const auto face = std::find_if(faces.begin(), faces.end(), [&](const Face &cycle) {
			return std::all_of(cycle.begin(), cycle.end(), [&](int i) { return actual.count(ids[i]); });
		});
		REQUIRE(face != faces.end());
		REQUIRE(covered.insert(int(face - faces.begin())).second);
		CAPTURE(f.local_primitive_id(0));
		const Eigen::VectorXd expected = reference_force(x, *face, ids, p);
		total += expected;
		CHECK((force(u, part, {}) - expected).norm() < 1e-11);
		Eigen::VectorXd by_id;
		pressure->compute_grad_volume_id(u, 7, part, {}, rule, by_id, 1., true);
		CHECK((by_id - expected).norm() < 1e-11);

		const auto open = pressure->classify_patches(part, {});
		REQUIRE(open.size() == 1);
		CHECK(open[0].closure == assembler::PressureClosure::Open);
		CHECK(open[0].n_rim_edges == 4);
		CHECK(open[0].n_free_rim_dofs == 12);
		const std::vector<int> fixed{3 * ids[(*face)[0]], 3 * ids[(*face)[2]] + 2};
		const Eigen::VectorXd projected = force(u, part, fixed);
		Eigen::VectorXd expected_free = expected;
		for (const int k : fixed)
			expected_free[k] = 0;
		CHECK((projected - expected_free).norm() < 1e-11);

		// The tangent for an open load generally has a skew part. Test every
		// free column, including columns of nodes away from the loaded face.
		StiffnessMatrix J;
		pressure->compute_energy_hess(u, part, fixed, rule, 1., false, J);
		const Eigen::MatrixXd tangent(J);
		CHECK((tangent - tangent.transpose()).norm() > 1e-3);
		for (int j = 0; j < u.size(); ++j)
		{
			if (std::find(fixed.begin(), fixed.end(), j) != fixed.end())
			{
				CHECK(tangent.row(j).isZero(1e-13));
				CHECK(tangent.col(j).isZero(1e-13));
				continue;
			}
			Eigen::VectorXd delta = Eigen::VectorXd::Zero(24);
			delta[j] = h;
			const Eigen::VectorXd fd = (force(u + delta, part, fixed) - force(u - delta, part, fixed)) / (2 * h);
			CHECK((fd - tangent.col(j)).norm() < 3e-9);
		}
	}
	REQUIRE(covered.size() == 6);
	const auto &all = patches[0].faces;
	CHECK((force(u, all, {}) - total).norm() < 1e-11);
	Eigen::Vector3d net = Eigen::Vector3d::Zero(), moment = Eigen::Vector3d::Zero();
	for (int i = 0; i < 8; ++i)
	{
		net += total.segment<3>(3 * ids[i]);
		moment += Eigen::Vector3d(x.row(i)).cross(total.segment<3>(3 * ids[i]));
	}
	CHECK(net.norm() < 1e-11);
	CHECK(moment.norm() < 1e-11);
	for (int i = 0; i < u.size(); ++i)
	{
		Eigen::VectorXd delta = Eigen::VectorXd::Zero(24);
		delta[i] = h;
		const double fd = (pressure->compute_energy(u + delta, all, rule, 1.) - pressure->compute_energy(u - delta, all, rule, 1.)) / (2 * h);
		CHECK(std::abs(fd - total[i]) < 1e-8);
	}
}

TEST_CASE("Quadratic brick pressure distinguishes edge nodes from the face interior", "[pressure_form][pressure_brick]")
{
	Eigen::MatrixXd X(8, 3);
	X << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
		0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1;
	State state;
	setup(state, X, 2, 1.);
	auto &form = dynamic_cast<varform::ElasticVarForm &>(*state.variational_formulation);
	const auto data = test::VarFormTestAccess::elastic_form_data(form);
	const auto pressure = test::VarFormTestAccess::build_pressure_assembler(form);
	const auto &all = pressure->pressure_boundary_patches();
	REQUIRE(all.size() == 1);
	REQUIRE(all[0].faces.size() == 6);
	REQUIRE(all[0].closure == assembler::PressureClosure::Closed);
	const auto positions = test::pressure::node_positions(data.bases, data.space.n_bases);
	const auto rim = test::pressure::nodes_where(positions, [](const Eigen::Vector3d &X) {
		return X[2] == 1 && (X[0] == 0 || X[0] == 1 || X[1] == 0 || X[1] == 1);
	});
	REQUIRE(rim.size() == 8);
	Boundary top;
	for (const auto &face : all[0].faces)
	{
		const auto &basis = data.bases[face.element_id()];
		const auto nodes = basis.local_nodes_for_primitive(face.global_primitive_id(0), data.mesh);
		if (std::all_of(nodes.begin(), nodes.end(), [&](int k) { return positions(basis.bases[k].global().front().index, 2) == 1; }))
			top.push_back(face);
	}
	REQUIRE(top.size() == 1);
	auto fixed = test::pressure::dofs_of(rim);
	const auto closed = pressure->classify_patches(top, fixed);
	REQUIRE(closed.size() == 1);
	CHECK(closed[0].closure == assembler::PressureClosure::FixedRim);
	CHECK(pressure->is_conservative(closed[0], 1.));
	Eigen::VectorXd force;
	pressure->compute_energy_grad(Eigen::VectorXd::Zero(data.space.ndof()), top, fixed, {{5, 5}}, 1., force);
	// The unrestrained center carries the integral of the biquadratic bubble.
	CHECK(std::abs(force.norm() - 4. / 9.) < 1e-12);
	fixed.pop_back();
	const auto opened = pressure->classify_patches(top, fixed);
	REQUIRE(opened.size() == 1);
	CHECK(opened[0].closure == assembler::PressureClosure::Open);
	CHECK(opened[0].n_free_rim_dofs == 1);
	CHECK_FALSE(pressure->is_conservative(opened[0], 1.));

	// Reject invalid reference faces before any corner-table lookup.
	mesh::LocalBoundary invalid(0, mesh::BoundaryType::QUAD);
	invalid.add_boundary_primitive(top.front().global_primitive_id(0), 6);
	CHECK_THROWS(pressure->compute_energy(Eigen::VectorXd::Zero(data.space.ndof()), {invalid}, {{4, 4}}, 1.));
}

TEST_CASE("Planar quadrilateral pressure follows the deformed perimeter", "[pressure_form][pressure_quad]")
{
	Eigen::MatrixXd X(4, 2);
	X << 0., 0., 2., 0., 2., 1., 0., 1.;
	State state;
	setup(state, X, 1, 2.);
	auto &form = dynamic_cast<varform::ElasticVarForm &>(*state.variational_formulation);
	const auto data = test::VarFormTestAccess::elastic_form_data(form);
	const auto pressure = test::VarFormTestAccess::build_pressure_assembler(form);
	const auto &all = pressure->pressure_boundary_patches();
	REQUIRE(all.size() == 1);
	REQUIRE(all.front().faces.size() == 4);
	CHECK(all.front().closure == assembler::PressureClosure::Closed);
	const auto &edges = all.front().faces;
	Eigen::VectorXd u = Eigen::VectorXd::Zero(data.space.ndof());
	for (const auto &b : data.bases.front().bases)
	{
		const auto &g = b.global().front();
		u.segment<2>(2 * g.index) << 0.3 * g.node.y() + 0.2, -0.2 * g.node.y() - 0.4;
	}
	const QuadratureOrders rule{{4, 4}};
	CHECK(std::abs(pressure->compute_energy(u, edges, rule, 1.) - 3.2) < 1e-12);
	Eigen::VectorXd g, plus, minus;
	pressure->compute_energy_grad(u, edges, {}, rule, 1., g);
	StiffnessMatrix tangent;
	pressure->compute_energy_hess(u, edges, {}, rule, 1., false, tangent);
	const double h = 1e-6;
	for (int i = 0; i < u.size(); ++i)
	{
		Eigen::VectorXd d = Eigen::VectorXd::Zero(u.size());
		d[i] = h;
		pressure->compute_energy_grad(u + d, edges, {}, rule, 1., plus);
		pressure->compute_energy_grad(u - d, edges, {}, rule, 1., minus);
		const double fd = (pressure->compute_energy(u + d, edges, rule, 1.) - pressure->compute_energy(u - d, edges, rule, 1.)) / (2 * h);
		CHECK(std::abs(fd - g[i]) < 1e-9);
		CHECK(((plus - minus) / (2 * h) - Eigen::VectorXd(tangent.col(i))).norm() < 1e-9);
	}
}
