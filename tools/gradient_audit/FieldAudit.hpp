#pragma once

// Optional diagnostic for OutData.cpp. See docs/gradient-reference-audit.md. No production gradient, inverse Jacobian, determinant
// or exact-gradient function is used to construct the independent estimates.
#include <fstream>
#include <cstdlib>
#include <limits>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <Eigen/LU>

namespace polyfem::io
{
	struct FieldAudit
	{
		double h = std::getenv("POLYFEM_AUDIT_RADIUS") ? std::stod(std::getenv("POLYFEM_AUDIT_RADIUS")) : 1. / 1024;
		struct Norms
		{
			long double l2 = 0, semi = 0, lp = 0;
			double maxval = 0, maxgrad = 0, old = 0, minjac = std::numeric_limits<double>::infinity(), lastgrad = 0;
			int worst_element = -1, worst_sample = -1;
			Eigen::MatrixXd worst_x, worst_derivative;
			void observe(int e, int k, double weight, double jac, double value, const Eigen::MatrixXd &gradient, const Eigen::MatrixXd &point)
			{
				if (!std::isfinite(jac) || !std::isfinite(value) || !gradient.allFinite())
					throw std::runtime_error("nonfinite stencil");
				const double g = gradient.norm();
				minjac = std::min(minjac, jac);
				if (k == 0)
					lastgrad = 0;
				lastgrad = std::max(lastgrad, g);
				maxval = std::max(maxval, value);
				old = std::max(maxval, lastgrad); // rule before 61af3d6f22
				if (g > maxgrad)
				{
					maxgrad = g;
					worst_element = e;
					worst_sample = k;
					worst_x = point;
					worst_derivative = gradient;
				}
				l2 += weight * jac * value * value;
				semi += weight * jac * g * g;
				lp += weight * jac * std::pow(value, 8);
			}
			json report() const
			{
				std::vector<double> coord, deriv;
				for (int k = 0; k < worst_x.size(); ++k)
					coord.push_back(worst_x(k));
				for (int k = 0; k < worst_derivative.size(); ++k)
					deriv.push_back(worst_derivative(k));
				return {{"err_linf", maxval}, {"err_linf_grad", maxgrad}, {"legacy", old}, {"last_grad", lastgrad}, {"err_l2", double(std::sqrt(std::abs(l2)))}, {"err_lp", double(std::pow(std::abs(lp), 1.L / 8))}, {"err_h1", double(std::sqrt(std::abs(l2) + std::abs(semi)))}, {"err_h1_semi", double(std::sqrt(std::abs(semi)))}, {"min_det", minjac}, {"element", worst_element}, {"sample", worst_sample}, {"point", coord}, {"physical_gradient", deriv}};
			}
		} coarse, fine, extrapolated;
		long long samples = 0;
		int mapped = 0, unmapped = 0;
		double peak_change = 0;
		int negative = 0, negative_native = 0, sign_conflicts = 0, mixed = 0;
		double min_abs_det = std::numeric_limits<double>::infinity(), worst_jac = 0, max_signed_defect = 0;
		// Shape VALUES times the global coefficient table, including constrained bases.
		static Eigen::MatrixXd interpolate(const basis::ElementBases &b, const Eigen::MatrixXd &points,
										   const Eigen::MatrixXd &coefficients)
		{
			std::vector<assembler::AssemblyValues> w(b.bases.size());
			b.evaluate_bases(points, w);
			if (w.size() != b.bases.size())
				throw std::runtime_error("incomplete shape values");
			Eigen::MatrixXd A(points.rows(), w.size());
			for (size_t i = 0; i < w.size(); ++i)
			{
				if (w[i].val.size() != points.rows())
					throw std::runtime_error("wrong number of samples");
				A.col(i) = w[i].val;
			}
			return A * coefficients;
		}
		void element(int e, const basis::ElementBases &b, const basis::ElementBases &gb,
					 const assembler::Problem &problem, double time, const Eigen::MatrixXd &sol, const int fields, const Eigen::MatrixXd &analytic_det)
		{
			quadrature::Quadrature quad;
			b.compute_quadrature(quad);
			const int dim = quad.points.cols(), count = quad.points.rows();
			if (count <= 0 || count != analytic_det.size() || (dim != 2 && dim != 3))
				throw std::runtime_error("unexpected rule");
			if (gb.has_parameterization)
				++mapped;
			else
				++unmapped;
			Eigen::MatrixXd U = Eigen::MatrixXd::Zero(b.bases.size(), fields);
			Eigen::MatrixXd X = Eigen::MatrixXd::Zero(gb.bases.size(), dim);
			for (size_t l = 0; l < b.bases.size(); ++l)
				for (const auto &c : b.bases[l].global())
					for (int a = 0; a < fields; ++a)
						U(l, a) += c.val * sol(c.index * fields + a);
			if (gb.has_parameterization)
				for (size_t l = 0; l < gb.bases.size(); ++l)
					for (const auto &c : gb.bases[l].global())
						X.row(l) += c.val * c.node;
			const double step = gb.has_parameterization ? h : h * (quad.points.colwise().maxCoeff() - quad.points.colwise().minCoeff()).maxCoeff();
			if (!(step > 0) || !std::isfinite(step))
				throw std::runtime_error("invalid stencil span");
			const double offsets[] = {-2., -1., -.5, .5, 1., 2.};
			int below = 0;
			for (int offset = 0; offset < count; offset += 128)
			{
				const int n = std::min(128, count - offset);
				Eigen::MatrixXd pts(n * (6 * dim + 1), dim);
				pts.topRows(n) = quad.points.middleRows(offset, n);
				for (int j = 0; j < dim; ++j)
					for (int s = 0; s < 6; ++s)
					{
						auto block = pts.middleRows(n * (1 + 6 * j + s), n);
						block = pts.topRows(n);
						block.col(j).array() += step * offsets[s];
					}
				Eigen::MatrixXd vals(pts.rows(), dim + fields);
				if (gb.has_parameterization)
					vals.leftCols(dim) = interpolate(gb, pts, X);
				else
					vals.leftCols(dim) = pts;
				vals.rightCols(fields) = interpolate(b, pts, U);
				if (problem.has_exact_sol())
				{
					Eigen::MatrixXd exact;
					problem.exact(vals.leftCols(dim), time, exact);
					if (exact.rows() != pts.rows() || exact.cols() != fields)
						throw std::runtime_error("mismatched exact field");
					vals.rightCols(fields) -= exact;
				}
				Eigen::MatrixXd dc(dim, dim + fields), df(dim, dim + fields);
				for (int k = 0; k < n; ++k)
				{
					for (int j = 0; j < dim; ++j)
					{
						auto v = [&](int s) { return vals.row(n * (1 + 6 * j + s) + k); };
						dc.row(j) = (8 * (v(4) - v(1)) - (v(5) - v(0))) / (12 * step);
						df.row(j) = (8 * (v(3) - v(2)) - (v(4) - v(1))) / (6 * step);
					}
					++samples;
					const auto record = [&](const Eigen::MatrixXd &D, Norms &stats) {
						const Eigen::MatrixXd J = D.leftCols(dim);
						if (!J.allFinite() || J.determinant() == 0.)
							throw std::runtime_error("singular numerical map");
						Eigen::MatrixXd gradient = J.partialPivLu().solve(D.rightCols(fields));
						stats.observe(e, k + offset, quad.weights(k + offset), J.determinant(), vals.row(k).tail(fields).norm(), gradient, vals.row(k).head(dim));
						return gradient;
					};
					auto gc = record(dc, coarse);
					auto gf = record(df, fine);
					const Eigen::MatrixXd D = (16 * df - dc) / 15;
					record(D, extrapolated);
					const double det = D.leftCols(dim).determinant(), native = analytic_det(k + offset);
					if (extrapolated.worst_element == e && extrapolated.worst_sample == k + offset)
						worst_jac = det;
					if (det < 0)
					{
						++negative;
						++below;
					}
					if (native < 0)
						++negative_native;
					if (native * det <= 0)
						++sign_conflicts;
					max_signed_defect = std::max(max_signed_defect, std::abs(det - native));
					min_abs_det = std::min(min_abs_det, std::abs(det));
					peak_change = std::max(peak_change, (gc - gf).norm());
				}
			}
			if (below && below < count)
				++mixed;
		}
		void write(int fields, double time, bool exact) const
		{
			std::ofstream stream(std::getenv("POLYFEM_GRADIENT_AUDIT"), std::ios::app);
			json rec = {{"samples", samples}, {"mapped", mapped}, {"unmapped", unmapped}, {"max_local_change", peak_change}, {"h", h}, {"time", time}, {"exact", exact}, {"fields", fields}, {"coarse", coarse.report()}, {"fine", fine.report()}, {"extrapolated", extrapolated.report()}};
			rec["orientation"] = {{"negative", negative}, {"negative_native", negative_native}, {"mixed", mixed}, {"sign_conflicts", sign_conflicts}, {"peak_det_difference", max_signed_defect}, {"min_abs_det", min_abs_det}, {"worst_gradient_det", worst_jac}};
			stream << rec.dump() << '\n';
			if (!stream)
				throw std::runtime_error("audit output failure");
		}
	};
} // namespace polyfem::io
