#pragma once

#include "TestTempPath.hpp"

// Helpers for the pressure-load tests. The force quadrature here is written
// independently of PressureAssembler: its own P2 triangle shape functions,
// its own collapsed Gauss rule, node roles found by position and the face
// orientation taken from the element's centroid.

#include <polyfem/basis/ElementBases.hpp>
#include <polyfem/mesh/LocalBoundary.hpp>
#include <polyfem/mesh/Mesh.hpp>

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

namespace polyfem::test::pressure
{
	class ScratchDirectory
	{
	public:
		explicit ScratchDirectory(const std::string &tag)
		{
			const auto prefix = test::unique_temp_path(tag);
			for (int i = 0;; ++i)
			{
				path = prefix.string() + "-" + std::to_string(i);
				if (std::filesystem::create_directory(path))
					break;
			}
		}

		~ScratchDirectory()
		{
			std::error_code error;
			std::filesystem::remove_all(path, error);
		}

		ScratchDirectory(const ScratchDirectory &) = delete;
		ScratchDirectory &operator=(const ScratchDirectory &) = delete;

		std::filesystem::path path;
	};

	/// Box [lo, hi] of n[0] x n[1] x n[2] cubes, six Kuhn tetrahedra per cube
	/// (conforming), positively oriented, written as MSH 2.2.
	inline std::filesystem::path write_box_mesh(
		const std::filesystem::path &path, const std::array<int, 3> &n,
		const Eigen::Vector3d &lo, const Eigen::Vector3d &hi)
	{
		const auto vid = [&](const int i, const int j, const int k) { return 1 + i + (n[0] + 1) * (j + (n[1] + 1) * k); };
		std::vector<Eigen::Vector3d> points;
		for (int k = 0; k <= n[2]; ++k)
			for (int j = 0; j <= n[1]; ++j)
				for (int i = 0; i <= n[0]; ++i)
					points.emplace_back(
						lo.x() + (hi.x() - lo.x()) * i / n[0],
						lo.y() + (hi.y() - lo.y()) * j / n[1],
						lo.z() + (hi.z() - lo.z()) * k / n[2]);

		const std::array orders{std::array{0, 1, 2}, std::array{0, 2, 1}, std::array{1, 0, 2}, std::array{1, 2, 0}, std::array{2, 0, 1}, std::array{2, 1, 0}};
		std::vector<std::array<int, 4>> tets;
		for (int k = 0; k < n[2]; ++k)
			for (int j = 0; j < n[1]; ++j)
				for (int i = 0; i < n[0]; ++i)
					for (const auto &order : orders)
					{
						std::array<int, 3> c{{i, j, k}};
						std::array<int, 4> tet;
						tet[0] = vid(c[0], c[1], c[2]);
						for (int s = 0; s < 3; ++s)
						{
							++c[order[s]];
							tet[s + 1] = vid(c[0], c[1], c[2]);
						}
						const Eigen::Vector3d a = points[tet[0] - 1];
						const double det = (points[tet[1] - 1] - a).cross(points[tet[2] - 1] - a).dot(points[tet[3] - 1] - a);
						if (det < 0)
							std::swap(tet[2], tet[3]);
						tets.push_back(tet);
					}

		std::ofstream out(path);
		REQUIRE(out.is_open());
		out.precision(17);
		out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n"
			<< points.size() << "\n";
		for (size_t v = 0; v < points.size(); ++v)
			out << v + 1 << " " << points[v].x() << " " << points[v].y() << " " << points[v].z() << "\n";
		out << "$EndNodes\n$Elements\n"
			<< tets.size() << "\n";
		for (size_t e = 0; e < tets.size(); ++e)
			out << e + 1 << " 4 2 0 1 " << tets[e][0] << " " << tets[e][1] << " " << tets[e][2] << " " << tets[e][3] << "\n";
		out << "$EndElements\n";
		return path;
	}

	/// Reference position of every basis node (rows: global basis index).
	inline Eigen::MatrixXd node_positions(const std::vector<basis::ElementBases> &bases, const int n_bases)
	{
		Eigen::MatrixXd positions = Eigen::MatrixXd::Constant(n_bases, 3, std::nan(""));
		for (const auto &element : bases)
			for (const auto &b : element.bases)
				for (const auto &g : b.global())
					positions.row(g.index) = g.node.leftCols(3);
		REQUIRE(positions.allFinite());
		return positions;
	}

	inline std::vector<int> nodes_where(const Eigen::MatrixXd &positions, const std::function<bool(const Eigen::Vector3d &)> &predicate)
	{
		std::vector<int> nodes;
		for (int i = 0; i < positions.rows(); ++i)
			if (predicate(positions.row(i).transpose()))
				nodes.push_back(i);
		return nodes;
	}

	/// DOF indices (node * 3 + d) of @p nodes for the components flagged in @p components.
	inline std::vector<int> dofs_of(const std::vector<int> &nodes, const std::array<bool, 3> &components = {{true, true, true}})
	{
		std::vector<int> dofs;
		for (const int node : nodes)
			for (int d = 0; d < 3; ++d)
				if (components[d])
					dofs.push_back(node * 3 + d);
		std::sort(dofs.begin(), dofs.end());
		return dofs;
	}

	/// Nodal follower-pressure force: f_i = int p(X) N_i (x_xi cross x_eta) dxi deta
	/// over every loaded face, oriented outward, for P2 triangles of straight
	/// (P1 geometry) tetrahedra. @p u is the nodal displacement (node * 3 + d).
	inline Eigen::VectorXd independent_pressure_force(
		const mesh::Mesh &mesh,
		const std::vector<basis::ElementBases> &bases,
		const std::vector<mesh::LocalBoundary> &local_boundary,
		const Eigen::VectorXd &u,
		const std::function<double(const Eigen::Vector3d &)> &p,
		const int n_bases)
	{
		// Five-point Gauss-Legendre on [-1, 1].
		const std::array<double, 5> gx{{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640}};
		const std::array<double, 5> gw{{0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891}};

		Eigen::VectorXd force = Eigen::VectorXd::Zero(3 * n_bases);
		for (const auto &lb : local_boundary)
		{
			const int e = lb.element_id();
			Eigen::Vector3d element_centroid = Eigen::Vector3d::Zero();
			for (int k = 0; k < 4; ++k)
				element_centroid += mesh.point(mesh.element_vertex(e, k)).transpose().head<3>() / 4;

			for (int f = 0; f < lb.size(); ++f)
			{
				const int face = lb.global_primitive_id(f);
				std::array<Eigen::Vector3d, 3> X;
				for (int a = 0; a < 3; ++a)
					X[a] = mesh.point(mesh.face_vertex(face, a)).transpose().head<3>();
				const Eigen::Vector3d face_centroid = (X[0] + X[1] + X[2]) / 3;
				if ((X[1] - X[0]).cross(X[2] - X[0]).dot(face_centroid - element_centroid) < 0)
					std::swap(X[1], X[2]);

				// Node roles by position: corners 0..2, then edges (0,1), (1,2), (2,0).
				std::array<Eigen::Vector3d, 6> role_position{{X[0], X[1], X[2], (X[0] + X[1]) / 2, (X[1] + X[2]) / 2, (X[2] + X[0]) / 2}};
				const double scale = (X[1] - X[0]).norm();
				std::array<int, 6> node;
				node.fill(-1);
				for (const auto &b : bases[e].bases)
					for (const auto &g : b.global())
						for (int r = 0; r < 6; ++r)
							if ((g.node.leftCols(3).transpose() - role_position[r]).norm() < 1e-10 * scale)
								node[r] = g.index;
				for (int r = 0; r < 6; ++r)
					REQUIRE(node[r] >= 0);

				std::array<Eigen::Vector3d, 6> x;
				for (int r = 0; r < 6; ++r)
					x[r] = role_position[r] + u.segment<3>(3 * node[r]);

				for (int qi = 0; qi < 5; ++qi)
					for (int qj = 0; qj < 5; ++qj)
					{
						// Collapsed (Duffy) map of the unit square onto the reference triangle.
						const double s = (gx[qi] + 1) / 2, r = (gx[qj] + 1) / 2;
						const double xi = s, eta = r * (1 - s);
						const double w = gw[qi] / 2 * gw[qj] / 2 * (1 - s);

						const std::array<double, 3> L{{1 - xi - eta, xi, eta}};
						const std::array<double, 3> dLdxi{{-1, 1, 0}};
						const std::array<double, 3> dLdeta{{-1, 0, 1}};
						std::array<double, 6> N, dNdxi, dNdeta;
						for (int a = 0; a < 3; ++a)
						{
							N[a] = L[a] * (2 * L[a] - 1);
							dNdxi[a] = (4 * L[a] - 1) * dLdxi[a];
							dNdeta[a] = (4 * L[a] - 1) * dLdeta[a];
						}
						const std::array edges{std::array{0, 1}, std::array{1, 2}, std::array{2, 0}};
						for (int k = 0; k < 3; ++k)
						{
							const int a = edges[k][0], b = edges[k][1];
							N[3 + k] = 4 * L[a] * L[b];
							dNdxi[3 + k] = 4 * (dLdxi[a] * L[b] + L[a] * dLdxi[b]);
							dNdeta[3 + k] = 4 * (dLdeta[a] * L[b] + L[a] * dLdeta[b]);
						}

						Eigen::Vector3d Xq = Eigen::Vector3d::Zero(), x_xi = Eigen::Vector3d::Zero(), x_eta = Eigen::Vector3d::Zero();
						for (int r6 = 0; r6 < 6; ++r6)
						{
							Xq += N[r6] * role_position[r6];
							x_xi += dNdxi[r6] * x[r6];
							x_eta += dNdeta[r6] * x[r6];
						}
						const Eigen::Vector3d area = x_xi.cross(x_eta);
						const double pq = p(Xq);
						for (int r6 = 0; r6 < 6; ++r6)
							force.segment<3>(3 * node[r6]) += w * pq * N[r6] * area;
					}
			}
		}
		return force;
	}

	/// FNV-1a hash of the bytes of a vector, for bit-identity across builds.
	inline std::uint64_t fnv1a(const Eigen::VectorXd &v)
	{
		std::uint64_t h = 1469598103934665603ULL;
		for (Eigen::Index i = 0; i < v.size(); ++i)
		{
			unsigned char bytes[sizeof(double)];
			std::memcpy(bytes, &v[i], sizeof(double));
			for (const unsigned char b : bytes)
			{
				h ^= b;
				h *= 1099511628211ULL;
			}
		}
		return h;
	}
} // namespace polyfem::test::pressure
