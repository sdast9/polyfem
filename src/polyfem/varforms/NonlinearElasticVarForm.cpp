#include <polyfem/io/ForkCheckpoint.hpp>
#include "NonlinearElasticVarForm.hpp"

#include <polyfem/assembler/AssemblerUtils.hpp>
#include <polyfem/assembler/MacroStrain.hpp>

#include <polyfem/mesh/mesh2D/Mesh2D.hpp>
#include <polyfem/mesh/mesh3D/Mesh3D.hpp>
#include <polyfem/mesh/collision_proxy/CollisionProxy.hpp>

#include <polyfem/utils/Logger.hpp>
#include <polyfem/utils/MatrixUtils.hpp>
#include <polyfem/utils/StringUtils.hpp>
#include <polyfem/utils/Timer.hpp>
#include <polyfem/utils/JSONUtils.hpp>
#include <polyfem/utils/Jacobian.hpp>

#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/io/Evaluator.hpp>
#include <polyfem/io/OBJWriter.hpp>
#include <polyfem/io/SolverCSVWriter.hpp>

#include <polyfem/solver/ALSolver.hpp>
#include <polyfem/solver/forms/BarrierContactForm.hpp>
#include <polyfem/solver/NLProblem.hpp>
#include <polyfem/solver/NLHomoProblem.hpp>
#include <polyfem/solver/forms/PeriodicContactForm.hpp>
#include <polyfem/solver/forms/lagrangian/MacroStrainLagrangianForm.hpp>
#include <polyfem/solver/forms/FrictionForm.hpp>
#include <polyfem/solver/forms/NormalAdhesionForm.hpp>
#include <polyfem/solver/forms/GCPContactForm.hpp>
#include <polyfem/solver/forms/TangentialAdhesionForm.hpp>
#include <polyfem/solver/forms/lagrangian/PeriodicBoundaryLagrangianForm.hpp>
#include <polyfem/time_integrator/ImplicitTimeIntegrator.hpp>

#include <igl/Timer.h>
#include <igl/edges.h>

#include <ipc/ipc.hpp>

#include <polysolve/linear/Solver.hpp>
#include <polysolve/nonlinear/Solver.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <fstream>
#include <chrono>
#include <polyfem/io/DiagnosticSchemas.hpp>
#include <polyfem/utils/getRSS.h>
#include <polyfem/solver/forms/InertiaForm.hpp>
#include <polyfem/solver/forms/BodyForm.hpp>
#include <polyfem/solver/forms/PressureForm.hpp>

namespace polyfem::varform
{
	using namespace solver;
	using namespace time_integrator;

	void NonlinearElasticVarForm::ensure_diagnostic_run_id()
	{
		if (!diagnostic_run_id_.empty())
			return;
		// One id for the manifest and the three RB-04 streams of a run.
		diagnostic_run_id_ = run_manifest_ ? run_manifest_->run_id()
										   : std::to_string(std::chrono::system_clock::now().time_since_epoch().count());
	}

	json NonlinearElasticVarForm::manifest_model_description() const
	{
		if (!solve_data_.contact_form)
			return {{"contact", "disabled"}};
		if (auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form))
			return barrier->model_description();
		return {{"form", solve_data_.contact_form->name()}, {"dhat", solve_data_.contact_form->dhat()}, {"coefficient_law", {{"value", nullptr}, {"unavailable_reason", "Only the barrier contact form describes its coefficient law"}}}};
	}

	void NonlinearElasticVarForm::record_manifest_step(
		const int step, const std::string &outcome, const std::string &phase,
		const json &termination, const json &lagging, const int stall_retunes,
		const double elapsed, const std::string &error, const Eigen::VectorXd &endpoint) const
	{
		if (!run_manifest_)
			return;
		try
		{
			// Compact: the numbers that identify what the attempt did, not the
			// RB-04 vectors. Every subsolve of this step from stats.solver_info.
			json subsolves = json::array();
			for (const auto &info : stats.solver_info)
			{
				if (!info.is_object() || info.value("t", -1) != step)
					continue;
				json entry = {{"type", info.value("type", std::string())}};
				if (info.contains("lag_i"))
					entry["lag_i"] = info["lag_i"];
				if (info.contains("weight"))
					entry["al_weight"] = info["weight"];
				if (info.contains("info") && info["info"].is_object())
				{
					const json &detail = info["info"];
					for (const char *key : {"iterations", "status", "outcome", "termination_reason", "directional_derivative", "restarts", "unchanged_restarts", "gradNorm", "energy"})
						if (detail.contains(key))
							entry[key] = detail[key];
					// RB-07: what each AL pass left behind -- the BC residual
					// (length units, sqrt of the summed squared constrained-DOF
					// residuals), PF-07's relative progress, whether the weight
					// was at its ceiling and the snap gate after the pass;
					// RBR-03: how many full-space states the stage retained
					// for its motion measures after the pass.
					for (const char *key : {"al_pass", "al_at_ceiling", "al_bc_residual", "al_relative_progress", "al_rolled_back", "al_moved", "al_retained_states"})
						if (detail.contains(key))
							entry[key] = detail[key];
					if (detail.contains("al_gate") && detail["al_gate"].is_object())
						entry["al_gate"] = {{"blocked_by", detail["al_gate"].value("blocked_by", json(nullptr))}, {"ccd_fraction", detail["al_gate"].value("ccd_fraction", json(nullptr))}};
				}
				subsolves.push_back(entry);
			}
			json compact_termination = json::object();
			if (termination.is_object())
				for (const char *key : {"outcome", "termination_reason", "directional_derivative", "restarts", "unchanged_restarts", "iterations", "status", "exception", "unavailable_reason"})
					if (termination.contains(key))
						compact_termination[key] = termination[key];
			// RB-07: an AL stage that ended under its budget leaves its reason
			// and pass history (al_stagnation) in the subsolve state at failure.
			json al_stagnation = nullptr;
			if (termination.is_object())
			{
				const json *source = &termination;
				if (termination.contains("subsolve_state_at_failure") && termination["subsolve_state_at_failure"].is_object())
					source = &termination["subsolve_state_at_failure"];
				if (source->contains("al_stagnation") && (*source)["al_stagnation"].is_object())
				{
					const json &details = (*source)["al_stagnation"];
					al_stagnation = json::object();
					for (const char *key : {"reason", "passes", "window", "weight_ceiling", "budget", "progress", "last_pass", "reference_pass", "history"})
						if (details.contains(key))
							al_stagnation[key] = details[key];
				}
			}
			json compact_lagging = json::object();
			if (lagging.is_object())
				for (const char *key : {"state", "iteration", "updated_lag_residual_norm_objective", "tolerance"})
					if (lagging.contains(key))
						compact_lagging[key] = lagging[key];
			json record = {
				{"step", step},
				{"time", args.contains("time") && args["time"].is_object() ? json(args["time"].value("t0", 0.) + step * args["time"].value("dt", 0.)) : json(nullptr)},
				{"outcome", outcome},
				{"phase", phase},
				{"wall_seconds", elapsed},
				{"termination", compact_termination},
				{"subsolves", subsolves},
				{"stall_retunes", stall_retunes},
				{"lagging", compact_lagging},
				{"al_stagnation", al_stagnation},
				{"error", error.empty() ? json(nullptr) : json(error)}};
			if (auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form))
			{
				const json state = barrier->diagnostic_state();
				json contact = json::object();
				for (const char *key : {"active_count", "trim_or_global_stiffness", "refresh_id", "batch_median", "batch_floor", "batch_cap", "curvature_fallback_count", "curvature_abs_fallback_count", "curvature_global_fallback_count", "interpolated_condensed_count", "interpolated_direction_count", "continued_count", "fresh_count", "coefficient_zero_count", "coefficient_nonfinite_count", "coefficient_range", "candidate_count"})
					if (state.contains(key))
						contact[key] = state[key];
				// What in this step depended on discrete history (canonical
				// pair keys record, 2026-10-05); observational.
				contact["history_sensitivity"] = barrier->history_sensitivity(endpoint);
				record["contact"] = contact;
			}
			else
				record["contact"] = nullptr;
			run_manifest_->record_step(record);
		}
		catch (const std::exception &e)
		{
			logger().warn("Run manifest step record failed: {}", e.what());
		}
	}

	void NonlinearElasticVarForm::configure_coefficient_diagnostics(int step, const std::string &phase)
	{
		auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form);
		if (!barrier)
			return;
		// EF-01: trim predictor candidates, independent of the (heavy)
		// physical diagnostics.
		if (args["output"].value("trim_predictors", false))
		{
			ensure_diagnostic_run_id();
			barrier->set_trim_predictor_observer([this, step, phase](const json &event) {
				json record = event;
				record["schema"] = io::schemas::TRIM_PREDICTORS;
				record["version"] = io::schemas::TRIM_PREDICTORS_VERSION;
				record["run_id"] = diagnostic_run_id_;
				record["step"] = step;
				record["phase"] = phase;
				std::ofstream file(resolve_output_path("trim-predictors.jsonl"), std::ios::app);
				file << record.dump() << std::endl;
				if (!file)
					throw std::runtime_error("Could not write trim predictor record");
			});
		}
		else
			barrier->set_trim_predictor_observer(nullptr);
		if (!args["output"].value("physical_diagnostics", false))
		{
			barrier->set_coefficient_observer(nullptr);
			return;
		}
		ensure_diagnostic_run_id();
		barrier->set_coefficient_observer([this, step, phase](const json &event) {
			json record = event;
			record["schema"] = io::schemas::COEFFICIENT_EVENT;
			record["version"] = io::schemas::COEFFICIENT_EVENT_VERSION;
			record["run_id"] = diagnostic_run_id_;
			record["step"] = step;
			record["phase"] = phase;
			record["scope"] = "Outer coefficient operations at identical full coordinates; excludes coordinate-only feature switches and time-weight changes";
			const double scale = solve_data_.time_integrator ? solve_data_.time_integrator->acceleration_scaling() : 1;
			record["acceleration_scaling"] = std::isfinite(scale) ? json(scale) : json(nullptr);
			const auto &delta = event.at("objective_change_at_fixed_coordinates");
			if (scale > 0 && std::isfinite(scale) && delta.is_number())
			{
				const double physical = delta.get<double>() / scale;
				record["energy_change_at_fixed_coordinates"] = std::isfinite(physical) ? json(physical) : json(nullptr);
			}
			else
				record["energy_change_at_fixed_coordinates"] = nullptr;
			record["free_contact_force_change_norm"] = nullptr;
			if (scale > 0 && std::isfinite(scale) && solve_data_.nl_problem
				&& event["before"]["gradient_objective"].is_array() && event["after"]["gradient_objective"].is_array())
			{
				const auto before = event["before"]["gradient_objective"].get<std::vector<double>>();
				const auto after = event["after"]["gradient_objective"].get<std::vector<double>>();
				if (before.size() == after.size())
				{
					Eigen::VectorXd change(before.size());
					for (size_t i = 0; i < before.size(); ++i)
						change[i] = (after[i] - before[i]) / scale;
					const double norm = solve_data_.nl_problem->full_to_reduced_grad(change).norm();
					if (std::isfinite(norm))
						record["free_contact_force_change_norm"] = norm;
				}
			}
			std::ofstream file(resolve_output_path("coefficient-events.jsonl"), std::ios::app);
			file << record.dump() << std::endl;
			if (!file)
				throw std::runtime_error("Could not write coefficient event");
		});
	}

	void NonlinearElasticVarForm::write_physical_diagnostics(
		int step, const Eigen::VectorXd &x, const Eigen::VectorXd &start,
		const std::string &outcome, const std::string &phase, const json &termination,
		const json &lagging, const json &observations, double elapsed, const std::string &error)
	{
		if (!args["output"].value("physical_diagnostics", false))
			return;
		const auto missing = [](const std::string &why) { return json{{"value", nullptr}, {"unavailable_reason", why}}; };
		const auto scalar = [&](double v) { return std::isfinite(v) ? json{{"value", v}} : missing("Nonfinite measurement"); };
		const auto vector = [&](const Eigen::VectorXd &v) {
			return v.allFinite() ? json{{"value", std::vector<double>(v.data(), v.data() + v.size())}} : missing("Nonfinite vector");
		};
		// Version 2 (RB-04 remainder): attempt summary and last proposal from the
		// iteration observer, the last internal iterate of a failed attempt,
		// retained candidate counts, and right-endpoint discrete work increments
		// under the declared convention. Version 3 (RB-09 decision, 2026-09-13):
		// physical_balance_pass is populated -- the endpoint force residual in
		// physical units against the run's peak external force -- and the
		// contact record carries the active-collision gap statistics. Every
		// earlier field keeps its meaning.
		json record = {{"schema", io::schemas::PHYSICAL_DIAGNOSTICS}, {"version", io::schemas::PHYSICAL_DIAGNOSTICS_VERSION}, {"run_id", diagnostic_run_id_}, {"step", step}, {"attempt", 1}, {"outcome", outcome}, {"phase", phase}, {"termination", termination}, {"lagging", lagging}, {"error", error}, {"solve_wall_seconds", scalar(elapsed)}, {"units", {{"displacement", "internal length"}, {"residual", "internal force = objective gradient / acceleration_scaling"}, {"energy", "internal energy"}, {"work", "internal energy; right-endpoint discrete estimates, not path integrals"}, {"ordering", "full FEM/system node-major DOFs, obstacles appended"}}}};
		record["time"] = args["time"].is_object() ? scalar(args["time"].value("t0", 0.) + step * args["time"].value("dt", 0.)) : missing("Static solve has no physical time");
		record["accepted_displacement"] = outcome == "accepted" ? vector(x - start) : missing("Attempt did not return an accepted endpoint");
		record["attempt_summary"] = observations.value("summary", json{{"unavailable_reason", "No attempt observation"}});
		record["proposed_displacement"] = observations.contains("proposed_displacement")
											  ? observations["proposed_displacement"]
											  : missing("No line-search proposal was observed in this attempt");
		record["barrier_energy_at_solve_start"] = observations.contains("barrier_energy_at_solve_start")
													  ? observations["barrier_energy_at_solve_start"]
													  : missing("Not measured at solve start");
		record["endpoint"] = vector(x);
		if (outcome == "accepted")
			record["coordinate_state"] = "Returned nonlinear solve endpoint, before time advancement";
		else
		{
			record["coordinate_state"] = "Retained caller coordinates with current attempt form state; the last internal Newton iterate is in last_internal_iterate";
			record["last_internal_iterate"] = observations.contains("last_internal_iterate")
												  ? observations["last_internal_iterate"]
												  : missing("No accepted Newton iterate was observed before the failure");
			// RB-06: what happens to that state right after this record; the
			// solve-start coordinates are the state the rollback restores.
			record["rollback"] = observations.contains("rollback") ? observations["rollback"] : missing("No rollback announced for this attempt");
			record["solve_start"] = start.size() == x.size() ? vector(start) : missing("Solve-start coordinates not retained");
		}
		record["work_convention"] = "Right-endpoint discrete increments: endpoint force dotted with the accepted displacement of this step, physical units; support force on the system sign; solved-lag friction; parameter-state energy change at the previous physical coordinates (docs/rb-04-work-convention.md). Not path integrals and not a physical balance.";
		record["physical_balance_pass"] = missing("Not evaluated: no complete endpoint measurement");
		const size_t rss = getCurrentRSS(), peak = getPeakRSS();
		record["current_rss_bytes"] = rss ? json{{"value", rss}} : missing("Platform RSS unavailable");
		record["peak_rss_bytes"] = peak ? json{{"value", peak}} : missing("Platform peak RSS unavailable");
		try
		{
			const double scale = solve_data_.time_integrator ? solve_data_.time_integrator->acceleration_scaling() : 1;
			record["acceleration_scaling"] = scalar(scale);
			if (!(scale > 0) || !std::isfinite(scale) || !x.allFinite())
				throw std::runtime_error("Invalid endpoint or acceleration scaling");
			Eigen::VectorXd residual = Eigen::VectorXd::Zero(x.size());
			// Sum of the non-elastic form gradients: the external forces on the
			// body (contact, friction, inertia, body, pressure) for the balance.
			Eigen::VectorXd external = Eigen::VectorXd::Zero(x.size());
			bool complete = true;
			record["forms"] = json::array();
			for (const auto &form : forms)
			{
				if (!form->enabled())
					continue;
				// AL prepares feasibility; its penalty/multiplier forces are not physical forces.
				if (dynamic_cast<const AugmentedLagrangianForm *>(form.get()))
					continue;
				json row = {{"name", form->name()}, {"weight", scalar(form->weight())}};
				Eigen::VectorXd g;
				double e;
				if (const auto *barrier = dynamic_cast<const BarrierContactForm *>(form.get()))
				{
					const auto snapshot = barrier->diagnostic_snapshot(x);
					snapshot.first_derivative(x, g);
					e = snapshot.value(x);
					const auto start_snapshot = snapshot.diagnostic_snapshot(start);
					record["barrier_start_energy_with_endpoint_snapshot"] = scalar(start_snapshot.value(start) / scale);
					record["barrier_start_energy_scope"] = "Solve-start coordinates evaluated with returned endpoint coefficient snapshot; not a sum of optimization-event work";
					if (outcome == "accepted" && args["output"].value("physical_diagnostics_contact_path", false))
					{
						try
						{
							record["contact_path"] = snapshot.diagnostic_path(start, x);
						}
						catch (const std::exception &error)
						{
							record["contact_path"] = missing(error.what());
						}
					}
					record["contact"] = snapshot.diagnostic_state();
					const double d2 = snapshot.collision_set().compute_minimum_distance(collision_mesh_, snapshot.compute_displaced_surface(x));
					record["contact"]["min_gap"] = std::isfinite(d2) ? scalar(std::sqrt(d2)) : missing("No active pair within dhat; global minimum not measured");
					record["contact"]["gap_scope"] = "Minimum over endpoint active stencils only";
					record["contact"]["gap_statistics"] = snapshot.gap_statistics(snapshot.compute_displaced_surface(x));
				}
				else if (form == solve_data_.elastic_form || form == solve_data_.body_form
						 || form == solve_data_.inertia_form || form == solve_data_.friction_form
						 || (form == solve_data_.pressure_form && boundary_.local_pressure_boundary.empty() && boundary_.local_pressure_cavity.empty()))
				{
					form->first_derivative(x, g);
					e = form->value(x);
				}
				else
				{
					row["measurement"] = missing("Form not covered by the observational endpoint contract");
					complete = false;
					record["forms"].push_back(row);
					continue;
				}
				if (g.size() != x.size() || !g.allFinite() || !std::isfinite(e))
					throw std::runtime_error("Invalid form measurement: " + form->name());
				if (form == solve_data_.elastic_form)
					record["elastic_energy"] = scalar(e / scale);
				if (form == solve_data_.contact_form)
					record["barrier_energy"] = scalar(e / scale);
				row["interpretation"] = form == solve_data_.inertia_form    ? "Incremental inertial objective; not kinetic energy"
										: form == solve_data_.friction_form ? "Frozen-lag friction potential; not integrated dissipation"
																			: "Potential energy contribution";
				row["objective"] = scalar(e);
				row["objective_divided_by_acceleration_scaling"] = scalar(e / scale);
				row["gradient_force_units"] = vector(g / scale);
				residual += g / scale;
				if (form != solve_data_.elastic_form)
					external += g / scale;
				record["forms"].push_back(row);
			}
			record["residual_complete"] = complete;
			record["full_residual"] = complete ? vector(residual) : missing("Unsupported active form; component sum is partial");
			record["free_residual_norm"] = complete ? scalar(solve_data_.nl_problem->full_to_reduced_grad(residual).norm()) : missing("Unsupported active form");
			record["full_residual_with_pre_update_friction"] = missing("No complete paired final friction-lag observation");
			record["free_residual_norm_with_pre_update_friction"] = missing("No complete paired final friction-lag observation");
			if (complete && lagging.contains("friction_before_update") && lagging.contains("friction_after_update")
				&& lagging["friction_before_update"].contains("gradient_force_units")
				&& lagging["friction_after_update"].contains("gradient_force_units"))
			{
				const auto before = lagging["friction_before_update"]["gradient_force_units"].get<std::vector<double>>();
				const auto after = lagging["friction_after_update"]["gradient_force_units"].get<std::vector<double>>();
				if (before.size() == size_t(residual.size()) && after.size() == before.size())
				{
					Eigen::VectorXd prior = residual;
					for (size_t i = 0; i < before.size(); ++i)
						prior[i] += before[i] - after[i];
					record["full_residual_with_pre_update_friction"] = vector(prior);
					record["free_residual_norm_with_pre_update_friction"] = scalar(solve_data_.nl_problem->full_to_reduced_grad(prior).norm());
				}
			}
			record["reactions"] = json::array();
			for (const auto &constraint : solve_data_.al_form)
			{
				if (dynamic_cast<const BCLagrangianForm *>(constraint.get()))
				{
					const auto &A = constraint->constraint_matrix();
					const Eigen::VectorXd bc_error = A * x - constraint->constraint_value();
					record["bc_error_inf"] = scalar(bc_error.size() ? bc_error.lpNorm<Eigen::Infinity>() : 0);
					record["reactions"].push_back({{"constraint", constraint->name()},
												   {"sign", "External support force on system = residual on prescribed DOFs; opposite is force on support"},
												   {"full_dof_vector", complete ? vector(A.transpose() * (A * residual)) : missing("Unsupported active form")}});
				}
			}
			if (!record.contains("bc_error_inf"))
				record["bc_error_inf"] = missing("No simple Dirichlet selector constraint");
			if (!record.contains("contact"))
				record["contact"] = missing("No supported active barrier contact form");

			// physical_balance_pass (RB-09 decision, 2026-09-13): the endpoint
			// force residual in physical units, separate from the solver's
			// scaled stopping criterion. Two conditions on the body's DOFs:
			// (1) the free residual norm (updated friction lag) and (2) the
			// global external-force identity -- non-elastic form forces on
			// the body plus the support force on its prescribed DOFs -- both
			// at most `tolerance` times the run's peak total absolute external
			// force. Normalizing by the peak keeps unloaded steps comparable;
			// with no external force recorded yet the flag is unavailable.
			record["physical_balance_pass"] = missing("Not evaluated");
			if (complete && outcome == "accepted")
			{
				const int n_body = (space_.n_bases - obstacle.n_vertices()) * mesh_->dimension();
				const int dim = mesh_->dimension();
				Eigen::VectorXd support = Eigen::VectorXd::Zero(x.size());
				for (const auto &constraint : solve_data_.al_form)
					if (dynamic_cast<const BCLagrangianForm *>(constraint.get()))
					{
						const auto &A = constraint->constraint_matrix();
						support += A.transpose() * (A * residual);
					}
				double peak_here = support.head(n_body).lpNorm<1>();
				for (const auto &form : forms)
				{
					if (!form->enabled() || form == solve_data_.elastic_form || dynamic_cast<const AugmentedLagrangianForm *>(form.get()))
						continue;
					for (const auto &row : record["forms"])
						if (row["name"] == form->name() && row.contains("gradient_force_units") && row["gradient_force_units"]["value"].is_array())
						{
							const auto g = row["gradient_force_units"]["value"].get<std::vector<double>>();
							double l1 = 0;
							for (int i = 0; i < n_body && i < int(g.size()); ++i)
								l1 += std::abs(g[i]);
							peak_here = std::max(peak_here, l1);
						}
				}
				diagnostic_peak_external_force_ = std::max(diagnostic_peak_external_force_, peak_here);
				const double tolerance = args["output"].value("physical_balance_tolerance", 1e-6);
				const double free_norm = solve_data_.nl_problem->full_to_reduced_grad(residual).norm();
				Eigen::VectorXd balance = Eigen::VectorXd::Zero(dim);
				for (int i = 0; i < n_body; ++i)
					balance[i % dim] += support[i] - external[i]; // support on the system, minus the gradient = force on the body
				json flag = {{"threshold", tolerance},
							 {"normalization", "Peak over this run's accepted records of the total absolute external force on the body's DOFs (L1 of the support force and of each non-elastic form force)"},
							 {"peak_external_force", scalar(diagnostic_peak_external_force_)},
							 {"free_residual_norm", scalar(free_norm)},
							 {"external_force_balance", vector(balance)},
							 {"friction_lag_state", solve_data_.friction_form && solve_data_.friction_form->enabled() ? "Updated lag: the finite-lag mismatch is part of the residual" : "No friction"},
							 {"criterion", "free_residual_norm <= threshold * peak and |external_force_balance| <= threshold * peak (docs/rb-09-validation.md, decision 2026-09-13)"}};
				if (diagnostic_peak_external_force_ > 0 && std::isfinite(free_norm) && balance.allFinite())
				{
					flag["free_residual_ratio"] = free_norm / diagnostic_peak_external_force_;
					// With friction the solved-lag residual shows how much of a
					// failure is the finite-lag mismatch alone.
					if (record["free_residual_norm_with_pre_update_friction"].contains("value") && record["free_residual_norm_with_pre_update_friction"]["value"].is_number())
						flag["solved_lag_free_residual_ratio"] = record["free_residual_norm_with_pre_update_friction"]["value"].get<double>() / diagnostic_peak_external_force_;
					flag["external_force_balance_ratio"] = balance.norm() / diagnostic_peak_external_force_;
					flag["value"] = free_norm <= tolerance * diagnostic_peak_external_force_ && balance.norm() <= tolerance * diagnostic_peak_external_force_;
				}
				else
				{
					flag["value"] = nullptr;
					flag["unavailable_reason"] = diagnostic_peak_external_force_ > 0 ? "Nonfinite residual or balance" : "No external force recorded yet in this run; the normalization is undefined";
				}
				record["physical_balance_pass"] = flag;
			}
			else if (!complete)
				record["physical_balance_pass"] = missing("Unsupported active form; the residual is partial");
			else
				record["physical_balance_pass"] = missing("Attempt did not return an accepted endpoint");

			// Right-endpoint discrete work increments of this accepted step
			// (docs/rb-04-work-convention.md). These are the declared
			// bookkeeping terms of the discrete budget, not path integrals.
			if (outcome == "accepted")
			{
				const Eigen::VectorXd dx = x - start;
				if (complete)
				{
					double support_work = 0;
					bool has_support = false;
					for (const auto &constraint : solve_data_.al_form)
						if (dynamic_cast<const BCLagrangianForm *>(constraint.get()))
						{
							const auto &A = constraint->constraint_matrix();
							support_work += (A.transpose() * (A * residual)).dot(dx);
							has_support = true;
						}
					double body_work = 0;
					bool has_body = false;
					for (const auto &row : record["forms"])
						if (row["name"] == "body" && row.contains("gradient_force_units") && row["gradient_force_units"]["value"].is_array())
						{
							const auto g = row["gradient_force_units"]["value"].get<std::vector<double>>();
							body_work = -Eigen::Map<const Eigen::VectorXd>(g.data(), g.size()).dot(dx);
							has_body = true;
						}
					record["support_work_increment"] = has_support ? scalar(support_work) : missing("No simple Dirichlet selector constraint");
					record["support_work_increment_convention"] = "Support force on the system (residual on prescribed DOFs) dotted with the accepted displacement; W_D,right of the work convention";
					record["body_load_work_increment"] = has_body ? scalar(body_work) : json{{"value", 0.}, {"convention", "No body/traction load form; identically zero"}};
					record["external_work_increment"] = has_support ? scalar(support_work + body_work) : missing("No simple Dirichlet selector constraint");
				}
				else
				{
					record["support_work_increment"] = missing("Unsupported active form; residual is partial");
					record["body_load_work_increment"] = missing("Unsupported active form; residual is partial");
					record["external_work_increment"] = missing("Unsupported active form; residual is partial");
				}

				if (!solve_data_.friction_form || !solve_data_.friction_form->enabled())
					record["frictional_dissipation_increment"] = {{"value", 0.}, {"convention", "No friction form; identically zero"}};
				else if (lagging.contains("friction_before_update") && lagging["friction_before_update"].contains("gradient_force_units"))
				{
					const auto g = lagging["friction_before_update"]["gradient_force_units"].get<std::vector<double>>();
					if (g.size() == size_t(dx.size()))
						record["frictional_dissipation_increment"] = scalar(Eigen::Map<const Eigen::VectorXd>(g.data(), g.size()).dot(dx));
					else
						record["frictional_dissipation_increment"] = missing("Pre-update friction gradient has the wrong size");
				}
				else
					record["frictional_dissipation_increment"] = missing("No pre-update friction observation for this attempt");
				record["frictional_dissipation_increment_convention"] = "Solved-lag friction gradient (before the final lag update) dotted with the accepted displacement; C_f,right of the work convention, a resistance-work estimate, not integrated continuum dissipation";

				if (!solve_data_.contact_form || !solve_data_.contact_form->enabled() || !record.contains("barrier_start_energy_with_endpoint_snapshot"))
					record["retuning_energy_change"] = solve_data_.contact_form && solve_data_.contact_form->enabled()
														   ? missing("No endpoint coefficient snapshot evaluation at the start coordinates")
														   : json{{"value", 0.}, {"convention", "No barrier contact form; identically zero"}};
				else if (!trajectory_accounting_.previous_endpoint_barrier_energy_available)
					record["retuning_energy_change"] = missing("Barrier energy of the previous physical endpoint is unavailable in this process");
				else if (!record["barrier_start_energy_with_endpoint_snapshot"].contains("value") || record["barrier_start_energy_with_endpoint_snapshot"]["value"].is_null())
					record["retuning_energy_change"] = missing("Start energy under the endpoint snapshot is unavailable");
				else
					record["retuning_energy_change"] = scalar(record["barrier_start_energy_with_endpoint_snapshot"]["value"].get<double>() - trajectory_accounting_.previous_endpoint_barrier_energy);
				record["retuning_energy_change_convention"] = "B(x_(n-1); theta_n) - B(x_(n-1); theta_(n-1)): barrier energy change from the coefficient state of the previous published endpoint to this endpoint's state, at the previous physical coordinates; P of the work convention. For the first accepted step of this process theta_(n-1) is the state at solve start.";
				record["previous_endpoint_barrier_energy"] = trajectory_accounting_.previous_endpoint_barrier_energy_available
																 ? scalar(trajectory_accounting_.previous_endpoint_barrier_energy)
																 : missing("Unavailable in this process");
			}
			else
			{
				for (const auto *key : {"support_work_increment", "body_load_work_increment", "external_work_increment", "frictional_dissipation_increment", "retuning_energy_change"})
					record[key] = missing("Attempt did not return an accepted endpoint");
			}
			if (solve_data_.time_integrator && !args.value("/time/quasistatic"_json_pointer, true) && mass_.rows() == x.size())
			{
				const Eigen::VectorXd v = solve_data_.time_integrator->compute_velocity(x);
				record["velocity"] = vector(v);
				record["kinetic_energy"] = scalar(.5 * v.dot(mass_ * v));
			}
			else
				record["kinetic_energy"] = missing("Quasistatic/static or incompatible mass dimensions");
			// Fresh assembly values avoid changing the production assembly cache.
			double min_det = std::numeric_limits<double>::infinity();
			size_t count = 0;
			const int dim = mesh_->dimension();
			const auto &bases = space_.basis_list();
			const auto &gbases = space_.geometry_basis_list();
			for (size_t i = 0; i < bases.size(); ++i)
			{
				assembler::ElementAssemblyValues vals;
				vals.compute(i, dim == 3, bases[i], gbases[i]);
				for (int q = 0; q < vals.quadrature.points.rows(); ++q)
				{
					Eigen::MatrixXd F = Eigen::MatrixXd::Identity(dim, dim);
					for (const auto &b : vals.basis_values)
						for (const auto &g : b.global)
							F += g.val * x.segment(g.index * dim, dim) * b.grad_t_m.row(q);
					const double det = F.determinant();
					if (!std::isfinite(det))
						throw std::runtime_error("Nonfinite sampled det(F)");
					min_det = std::min(min_det, det);
					++count;
				}
			}
			record["min_det_F"] = scalar(min_det);
			record["det_F_sampling"] = {{"scope", "Element assembly quadrature points; not a global injectivity certificate"}, {"count", count}};
		}
		catch (const std::exception &e)
		{
			record["measurement_error"] = e.what();
			for (const auto *key : {"full_residual", "free_residual_norm", "bc_error_inf", "reactions", "contact", "kinetic_energy", "min_det_F",
									"support_work_increment", "body_load_work_increment", "external_work_increment", "frictional_dissipation_increment", "retuning_energy_change"})
				if (!record.contains(key))
					record[key] = missing(std::string("Measurement failed: ") + e.what());
		}
		for (const auto *key : {"elastic_energy", "barrier_energy"})
			if (!record.contains(key))
				record[key] = missing("Form absent, disabled or not measured");

		// Cumulative right-endpoint sums over the accepted endpoints of this
		// process; a single unavailable increment makes the sum unavailable.
		if (outcome == "accepted")
		{
			auto &acc = trajectory_accounting_;
			const auto accumulate = [&](const char *key, double &sum, bool &available) {
				const json &increment = record[key];
				if (available && increment.contains("value") && increment["value"].is_number())
					sum += increment["value"].get<double>();
				else
					available = false;
			};
			accumulate("external_work_increment", acc.external_work, acc.external_work_available);
			accumulate("frictional_dissipation_increment", acc.frictional_dissipation, acc.frictional_dissipation_available);
			accumulate("retuning_energy_change", acc.retuning_energy_change, acc.retuning_energy_change_available);
			++acc.accepted_steps;
			const auto cumulative = [&](double sum, bool available) {
				return available ? scalar(sum) : missing("An increment of an earlier or this accepted step in this process was unavailable");
			};
			record["external_work_cumulative"] = cumulative(acc.external_work, acc.external_work_available);
			record["frictional_dissipation_cumulative"] = cumulative(acc.frictional_dissipation, acc.frictional_dissipation_available);
			record["retuning_energy_change_cumulative"] = cumulative(acc.retuning_energy_change, acc.retuning_energy_change_available);
			record["cumulative_scope"] = fmt::format("Sum over the {} accepted endpoint(s) of this process; a restarted process starts at zero", acc.accepted_steps);
			// The published endpoint's coefficient state becomes theta_(n-1) of the next step.
			acc.has_previous_endpoint = true;
			acc.previous_endpoint_barrier_energy_available = record["barrier_energy"].contains("value") && record["barrier_energy"]["value"].is_number();
			acc.previous_endpoint_barrier_energy = acc.previous_endpoint_barrier_energy_available ? record["barrier_energy"]["value"].get<double>() : 0;
		}
		std::ofstream file(resolve_output_path("physical-diagnostics.jsonl"), std::ios::app);
		file << record.dump() << std::endl;
		if (!file)
			logger().warn("Could not write physical diagnostics for step {}", step);
	}

	void NonlinearElasticVarForm::init(const std::string &formulation, const Units &units, const json &args, const std::string &out_path)
	{
		json clean_args = args;
		const bool contact_dhat_was_explicit = clean_args["contact"].value("_dhat_was_explicit", false);
		clean_args["contact"].erase("_dhat_was_explicit");
		ElasticVarForm::init(formulation, units, clean_args, out_path);
		contact_dhat_was_explicit_ = contact_dhat_was_explicit;
	}

	void NonlinearElasticVarForm::reset()
	{
		ElasticVarForm::reset();
		collision_mesh_ = ipc::CollisionMesh();
		periodic_collision_mesh_ = ipc::CollisionMesh();
		periodic_collision_mesh_to_basis_.resize(0);
		obstacle.clear();
		solve_data_ = solver::SolveData();
		diagnostic_run_id_.clear();
		forms.clear();
		macro_strain_constraint_ = assembler::MacroStrainValue();
		displacement_gradient_.resize(0, 0);
		elasticity_pressure_assembler = nullptr;
		damping_assembler_ = nullptr;
		damping_prev_assembler_ = nullptr;
		contact_dhat_was_explicit_ = false;
	}

	bool NonlinearElasticVarForm::has_macro_strain() const
	{
		return args.contains("/constraints/macro_displacement_gradient"_json_pointer);
	}

	void NonlinearElasticVarForm::load_mesh(const mesh::Mesh &mesh, const json &args)
	{
		ElasticVarForm::load_mesh(mesh, args);
	}

	void NonlinearElasticVarForm::set_obstacle(mesh::Obstacle &&loaded_obstacle)
	{
		obstacle = std::move(loaded_obstacle);
	}

	io::OutputSpace NonlinearElasticVarForm::output_space() const
	{
		auto space = ElasticVarForm::output_space();
		space.collision_mesh = is_contact_enabled() ? &collision_mesh_ : nullptr;
		space.obstacle = &obstacle;
		return space;
	}

	io::OutputFieldFunction NonlinearElasticVarForm::snapshot_output_fields(
		const Eigen::MatrixXd &solution, const io::OutGeometryData::ExportOptions &opts,
		const io::OutputSpace &space, const double time, const double dt) const
	{
		auto elastic_fields = snapshot_elastic_output_fields(solution, opts, space.obstacle,
															 solve_data_.time_integrator.get(), solve_data_.named_forms(),
															 solve_data_.elastic_form.get(), solve_data_.contact_form.get(), time);
		std::vector<io::OutputField> contact_fields;
		if (space.collision_mesh && (opts.contact_forces || opts.friction_forces || opts.normal_adhesion_forces || opts.tangential_adhesion_forces || (!opts.fields.empty() && opts.export_field("adaptive_dhat"))))
		{
			io::OutputSample sample;
			sample.points = space.collision_mesh->rest_positions();
			sample.domain = io::OutputSample::Domain::Contact;
			sample.cell_count = space.collision_mesh->dim() == 3 ? space.collision_mesh->num_faces() : space.collision_mesh->num_edges();
			sample.time = time;
			sample.dt = dt;
			contact_fields = output_fields(sample, solution, {opts.fields});
		}
		return [elastic_fields = std::move(elastic_fields), contact_fields = std::move(contact_fields)](const io::OutputSample &sample) {
			return sample.domain == io::OutputSample::Domain::Contact ? contact_fields : elastic_fields(sample);
		};
	}

	std::vector<io::OutputField> NonlinearElasticVarForm::output_fields(
		const io::OutputSample &sample,
		const Eigen::MatrixXd &solution,
		const io::OutputFieldOptions &options) const
	{
		std::vector<io::OutputField> fields = elastic_output_fields(
			sample, solution, options, &obstacle, solve_data_.time_integrator.get(),
			solve_data_.named_forms(), solve_data_.elastic_form.get(), solve_data_.contact_form.get());
		if (!mesh_ || !problem || solution.size() <= 0)
			return fields;
		if (sample.domain != io::OutputSample::Domain::Contact)
			return fields;

		const int actual_dim = problem->is_scalar() ? 1 : mesh_->dimension();
		const auto &paraview_options = args["output"]["paraview"]["options"];
		const bool explicit_fields = !options.fields.empty();

		const auto has_field = [&](const std::string &name) {
			return std::any_of(fields.begin(), fields.end(), [&](const io::OutputField &field) {
				return field.association == io::OutputField::Association::Point && field.name == name;
			});
		};

		const auto append_collision_dof_field = [&](const std::string &name, const Eigen::MatrixXd &dof_values) {
			if (has_field(name) || dof_values.size() <= 0)
				return;

			Eigen::MatrixXd values = collision_mesh_.map_displacements(utils::unflatten(dof_values, actual_dim));
			if (values.rows() == sample.points.rows())
				fields.push_back({name, values, io::OutputField::Association::Point});
		};

		const auto append_collision_form_force = [&](const std::string &name, const std::shared_ptr<solver::Form> &form) {
			if (!form || !form->enabled() || sample.points.rows() != collision_mesh_.rest_positions().rows())
				return;

			// Contact-only output must use the same saved phase as nodal forces.
			const auto *integrator = solve_data_.time_integrator.get();
			const double scaling = integrator ? integrator->acceleration_scaling() : 1;
			append_collision_dof_field(name, nodal_output_force(form->name(), form.get(), integrator, solution.col(0), sample.time, scaling));
		};

		if (paraview_options["forces"] && !problem->is_scalar())
		{
			const double s = solve_data_.time_integrator ? solve_data_.time_integrator->acceleration_scaling() : 1;
			for (const auto &[name, form] : solve_data_.named_forms())
			{
				const std::string field_name = name + "_forces";
				if (!options.export_field(field_name))
					continue;

				append_collision_dof_field(field_name, nodal_output_force(
														   name, form.get(), solve_data_.time_integrator.get(), solution, sample.time, s));
			}
		}

		if (options.export_field("gradient_of_elastic_potential") && solve_data_.elastic_form)
		{
			Eigen::VectorXd potential_grad;
			solve_data_.elastic_form->first_derivative(solution, potential_grad);
			append_collision_dof_field("gradient_of_elastic_potential", potential_grad);
		}

		if (options.export_field("gradient_of_contact_potential") && solve_data_.contact_form && solve_data_.contact_form->weight() > 0)
		{
			Eigen::VectorXd potential_grad;
			solve_data_.contact_form->first_derivative(solution, potential_grad);
			potential_grad *= -solve_data_.contact_form->barrier_stiffness() / solve_data_.contact_form->weight();
			append_collision_dof_field("gradient_of_contact_potential", potential_grad);
		}

		if (options.export_field("displacement"))
			append_collision_dof_field("displacement", solution);
		if (options.export_field("solution"))
			append_collision_dof_field("solution", solution);

		if ((paraview_options["contact_forces"] || explicit_fields) && options.export_field("contact_forces"))
			append_collision_form_force("contact_forces", solve_data_.contact_form);
		if ((paraview_options["friction_forces"] || explicit_fields) && options.export_field("friction_forces"))
			append_collision_form_force("friction_forces", solve_data_.friction_form);
		if ((paraview_options["normal_adhesion_forces"] || explicit_fields) && options.export_field("normal_adhesion_forces"))
			append_collision_form_force("normal_adhesion_forces", solve_data_.normal_adhesion_form);
		if ((paraview_options["tangential_adhesion_forces"] || explicit_fields) && options.export_field("tangential_adhesion_forces"))
			append_collision_form_force("tangential_adhesion_forces", solve_data_.tangential_adhesion_form);

		if (explicit_fields
			&& options.export_field("adaptive_dhat")
			&& args["contact"]["use_gcp_formulation"]
			&& args["contact"]["use_adaptive_dhat"])
		{
			const auto gcp = std::dynamic_pointer_cast<solver::GCPContactForm>(solve_data_.contact_form);
			if (gcp)
			{
				const auto &set = gcp->collision_set();
				if (actual_dim == 2)
				{
					Eigen::VectorXd dhats(collision_mesh_.num_edges());
					for (int e = 0; e < dhats.size(); ++e)
						dhats(e) = set.get_edge_dhat(e);
					fields.push_back({"dhat", dhats, io::OutputField::Association::Cell});
				}
				else
				{
					Eigen::VectorXd dhats(collision_mesh_.num_faces());
					for (int f = 0; f < dhats.size(); ++f)
						dhats(f) = set.get_face_dhat(f);
					fields.push_back({"dhat_face", dhats, io::OutputField::Association::Cell});

					Eigen::VectorXd vertex_dhats(collision_mesh_.num_vertices());
					for (int v = 0; v < vertex_dhats.size(); ++v)
						vertex_dhats(v) = set.get_vert_dhat(v);
					fields.push_back({"dhat_vert", vertex_dhats, io::OutputField::Association::Point});
				}
			}
		}

		return fields;
	}

	void NonlinearElasticVarForm::build_basis(mesh::Mesh &mesh, const bool iso_parametric, const json &args)
	{
		ElasticVarForm::build_basis(mesh, iso_parametric, args);

		problem->setup_bc(
			mesh, assembler::BoundaryKind::NormalAlignedNeumann, /*fe_space_id=*/-1,
			boundary_.total_local_boundary, boundary_.local_pressure_boundary);
		problem->setup_bc(
			mesh, assembler::BoundaryKind::PressureCavity, /*fe_space_id=*/-1,
			boundary_.total_local_boundary, boundary_.local_pressure_cavity);

		// Legacy nonlinear/contact code assumes the displacement space includes obstacle vertices.
		// The shared build path only counts FE bases, so extend it here
		// before constructing collision/contact state.
		const int n_fe_bases = space_.n_bases;
		space_.n_bases += obstacle.n_vertices();

		// RB-11 (RB-09 unit observation): the nonlinear stopping tolerance is
		// grad_norm * F0 * L^1.5 with the SI default F0 = 1e4 -- declared
		// non-SI base units keep that number, so the force tolerance changes
		// with the unit system unless F0 is set explicitly.
		if (!(units.length() == "m" && units.mass() == "kg" && units.time() == "s")
			&& args["solver"]["advanced"]["characteristic_force_density"].get<double>() == 10000.0)
			logger().warn(
				"units are {} / {} / {} but solver.advanced.characteristic_force_density is the SI default 1e4: the nonlinear stopping tolerance is scaled by F0 (L2 norm: F0 * L^1.5 in 3D, F0 * L in 2D; Linf: F0; NLProblem::grad_norm_rescaling), so it is not the same force tolerance as in SI units; set characteristic_force_density for this unit system (RB-09: a 3D L2 length rescaling by s needs F0 * s^-1.5)",
				units.length(), units.mass(), units.time());

		if (is_contact_enabled())
		{
			logger().info("Building collision mesh...");
			build_collision_mesh(mesh, args);
			preprocess_contact_parameters();

			if (args["contact"]["periodic"])
				build_periodic_collision_mesh();
		}

		logger().info("Done!");

		for (int i = n_fe_bases; i < space_.n_bases; ++i)
		{
			for (int d = 0; d < mesh.dimension(); ++d)
				boundary_.boundary_nodes.push_back(i * mesh.dimension() + d);
		}

		boundary_.normalize_boundary_nodes();
	}

	void NonlinearElasticVarForm::preprocess_contact_parameters()
	{
		if (!is_contact_enabled())
			return;

		double min_boundary_edge_length = std::numeric_limits<double>::max();
		for (const auto &edge : collision_mesh_.edges().rowwise())
		{
			const VectorNd v0 = collision_mesh_.rest_positions().row(edge(0));
			const VectorNd v1 = collision_mesh_.rest_positions().row(edge(1));
			min_boundary_edge_length = std::min(min_boundary_edge_length, (v1 - v0).norm());
		}

		double dhat = Units::convert(args["contact"]["dhat"], units.length());
		args["contact"]["epsv"] = Units::convert(args["contact"]["epsv"], units.velocity());

		if (!contact_dhat_was_explicit_
			&& std::isfinite(min_boundary_edge_length)
			&& dhat > min_boundary_edge_length)
		{
			dhat = args["contact"]["dhat_percentage"].get<double>() * min_boundary_edge_length;
			logger().info("dhat set to {}", dhat);
		}
		else if (std::isfinite(min_boundary_edge_length) && dhat > min_boundary_edge_length)
		{
			logger().warn("dhat larger than min boundary edge, {} > {}", dhat, min_boundary_edge_length);
		}

		args["contact"]["dhat"] = dhat;

		// RB-11 (RB-09 unit observation): the toolkit's Tight-Inclusion CCD
		// (ipc/ccd/tight_inclusion_ccd.cpp, unchanged upstream code) truncates
		// a colliding trial step so that the separation stays at least
		// d_min + min((1 - c) * (d_0 - d_min), 1e-4 length units), with c the
		// conservative rescaling and d_0 the distance at the start of the
		// step: the 1e-4 is a cap on the extra clearance of one step, not a
		// floor on the gap (later steps start closer and can approach further).
		// Because the cap is an absolute length, the same scene in another
		// length unit takes a different first-contact iterate; RB-09 measured
		// the consequence (a x256 emergency trim bump in a millimetre run with
		// 1e-4/dhat = 1e-4 against x7.6 in metres with 0.1). Reported, not
		// changed: CCD and the trial-displacement cap stay as they are.
		{
			constexpr double ccd_clearance_cap = 1e-4;
			const double ratio = ccd_clearance_cap / dhat;
			if (ratio < 1e-2)
				logger().warn(
					"Tight-Inclusion CCD caps the per-step clearance at 1e-4 length units = {:.2g} dhat (dhat = {} {}); RB-09 measured a different first-contact iterate and barrier-stiffness history than the same scene in metres (unit systems are not equivalent under this absolute cap). Measured limit, not a prescription.",
					ratio, dhat, units.length());
			else
				logger().info("Tight-Inclusion CCD per-step clearance cap 1e-4 length units = {:.2g} dhat", ratio);
		}
	}

	void NonlinearElasticVarForm::build_rhs_assembler()
	{
		json rhs_solver_params = args["solver"]["linear"];
		if (!rhs_solver_params.contains("Pardiso"))
			rhs_solver_params["Pardiso"] = {};
		rhs_solver_params["Pardiso"]["mtype"] = -2;

		const int size = problem->is_scalar() ? 1 : mesh_->dimension();

		solve_data_.rhs_assembler = std::make_shared<assembler::RhsAssembler>(
			*primary_assembler_, *mesh_, space_.mesh_nodes.get(), &obstacle,
			boundary_.dirichlet_nodes, boundary_.neumann_nodes,
			boundary_.dirichlet_nodes_position, boundary_.neumann_nodes_position,
			space_.n_bases, size, space_.basis_list(), space_.geometry_basis_list(), mass_ass_vals_cache_, *problem, resources_,
			args["space"]["advanced"]["bc_method"],
			rhs_solver_params,
			/*fe_space_id=*/-1);
		rhs_assembler_ = solve_data_.rhs_assembler;
	}

	void NonlinearElasticVarForm::build_collision_mesh(
		const mesh::Mesh &mesh,
		const json &args)
	{
		build_collision_mesh(
			mesh, space_.n_bases, space_.basis_list(), space_.geometry_basis_list(), boundary_.total_local_boundary, obstacle,
			args, resources_,
			space_.space_in_node_to_node, collision_mesh_);
	}

	void NonlinearElasticVarForm::build_collision_mesh(
		const mesh::Mesh &mesh,
		const int n_bases,
		const std::vector<basis::ElementBases> &bases,
		const std::vector<basis::ElementBases> &geom_bases,
		const std::vector<mesh::LocalBoundary> &total_local_boundary,
		const mesh::Obstacle &obstacle,
		const json &args,
		const io::ResourceIO &resources,
		const Eigen::VectorXi &in_node_to_node,
		ipc::CollisionMesh &collision_mesh_)
	{
		Eigen::MatrixXd collision_vertices;
		Eigen::VectorXi collision_codim_vids;
		Eigen::MatrixXi collision_edges, collision_triangles;
		std::vector<Eigen::Triplet<double>> displacement_map_entries;

		// RB-22: which extraction built the FE surface and what it skipped.
		// A contact-enabled scene must get a complete surface or a named
		// error; a silently partial or empty one corrupts the Hessian sizes
		// downstream (empty displacement map + padded vertex rows = an
		// identity map larger than the DOF vector).
		io::OutGeometryData::BoundaryExtractionReport extraction_report;
		std::string extraction_name = "preconstructed collision proxy";

		const auto extract_default_collision_mesh = [&]() {
			if (!mesh.is_volume() && args.at("/space/basis_type"_json_pointer) == "Bernstein")
			{
				extraction_name = "Bernstein boundary sampling (2D)";
				io::OutGeometryData::extract_boundary_mesh_2d_sampled(
					mesh, n_bases - obstacle.n_vertices(), bases, geom_bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					0, &extraction_report);
			}
			else if (args.at("/space/basis_type"_json_pointer) == "Bernstein")
			{
				extraction_name = "Bernstein boundary sampling (3D)";
				io::OutGeometryData::extract_boundary_mesh_sampled(
					mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					0, &extraction_report, &geom_bases);
			}
			else if (args.at("/space/basis_type"_json_pointer) == "Spline")
			{
				extraction_name = "max_order lattice sampling (spline basis)";
				io::OutGeometryData::extract_boundary_mesh_sampled(
					mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					/*sampling_order=*/0, &extraction_report);
			}
			else if (io::OutGeometryData::has_high_order_hex_boundary(mesh, bases, total_local_boundary))
			{
				// RB-22 default (user decision 2026-09-12): Q2+/serendipity
				// hexahedral boundaries get the DOF-resolution proxy -- every
				// proxy vertex is a node with an exact displacement-map row,
				// conforming by construction, the same oriented surface as the
				// max_order lattice on Lagrange Q2 -- instead of the Q1-only
				// default extraction that skipped their faces. Q1 hexahedra
				// keep the centroid split; simplicial meshes are untouched.
				extraction_name = "the DOF-resolution proxy (high-order hexahedra)";
				io::OutGeometryData::extract_boundary_mesh_nodal(
					mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					&extraction_report);
			}
			else
			{
				extraction_name = "the default boundary extraction";
				io::OutGeometryData::extract_boundary_mesh(
					mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					&extraction_report);
			}
		};

		if (args.contains("/contact/collision_mesh"_json_pointer)
			&& args.at("/contact/collision_mesh/enabled"_json_pointer).get<bool>())
		{
			const json collision_mesh_args = args.at("/contact/collision_mesh"_json_pointer);
			if (collision_mesh_args.contains("linear_map"))
			{
				assert(displacement_map_entries.empty());
				assert(collision_mesh_args.contains("mesh"));
				// TODO: handle transformation per geometry
				const json transformation = utils::json_as_array(args["geometry"])[0]["transformation"];
				mesh::load_collision_proxy(
					resources,
					collision_mesh_args["mesh"].get<std::string>(),
					collision_mesh_args["linear_map"].get<std::string>(),
					in_node_to_node, transformation, collision_vertices, collision_codim_vids,
					collision_edges, collision_triangles, displacement_map_entries);
			}
			else if (collision_mesh_args.contains("tessellation_type")
					 && collision_mesh_args["tessellation_type"] == "max_order")
			{
				extraction_name = "max_order lattice sampling";
				if (!mesh.is_volume() && args.at("/space/basis_type"_json_pointer) != "Spline")
				{
					int order = utils::json_value<int>(collision_mesh_args, "sampling_order", 0);
					if (order == 0)
						for (const auto &lb : total_local_boundary)
							if (!bases[lb.element_id()].bases.empty())
								order = std::max(order, bases[lb.element_id()].bases.front().order());
					polyfem::io::OutGeometryData::extract_boundary_mesh_2d_sampled(
						mesh, n_bases - obstacle.n_vertices(), bases, geom_bases, total_local_boundary,
						collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
						order, &extraction_report);
				}
				else
				{
					io::OutGeometryData::extract_boundary_mesh_sampled(
						mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
						collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
						utils::json_value<int>(collision_mesh_args, "sampling_order", 0), &extraction_report,
						args.at("/space/basis_type"_json_pointer) == "Bernstein" ? &geom_bases : nullptr);
				}
			}
			else if (collision_mesh_args.contains("tessellation_type")
					 && collision_mesh_args["tessellation_type"] == "dof")
			{
				extraction_name = "the DOF-resolution proxy";
				io::OutGeometryData::extract_boundary_mesh_nodal(
					mesh, n_bases - obstacle.n_vertices(), bases, total_local_boundary,
					collision_vertices, collision_edges, collision_triangles, displacement_map_entries,
					&extraction_report);
			}
			else if (collision_mesh_args.contains("max_edge_length"))
			{
				logger().debug(
					"Building collision proxy with max edge length={} ...",
					collision_mesh_args["max_edge_length"].get<double>());
				igl::Timer timer;
				timer.start();
				build_collision_proxy(
					bases, geom_bases, total_local_boundary, n_bases, mesh.dimension(),
					collision_mesh_args["max_edge_length"], collision_vertices,
					collision_triangles, displacement_map_entries,
					collision_mesh_args["tessellation_type"]);
				if (collision_triangles.size())
					igl::edges(collision_triangles, collision_edges);
				timer.stop();
				logger().debug(
					"Done (took {:g}s, {} vertices, {} triangles)",
					timer.getElapsedTime(),
					collision_vertices.rows(), collision_triangles.rows());
			}
			else
			{
				extract_default_collision_mesh();
			}
		}
		else
		{
			extract_default_collision_mesh();
		}

		std::vector<bool> is_orientable_vertex(collision_vertices.rows(), true);
		std::vector<bool> is_fixed_vertex(collision_vertices.rows(), false);

		// n_bases already contains the obstacle vertices
		const int num_fe_nodes = n_bases - obstacle.n_vertices();
		const int num_fe_collision_vertices = collision_vertices.rows();
		assert(collision_edges.size() == 0 || collision_edges.maxCoeff() < num_fe_collision_vertices);
		assert(collision_triangles.size() == 0 || collision_triangles.maxCoeff() < num_fe_collision_vertices);

		// RB-22 contract: refuse an incomplete or empty FE collision surface
		// instead of building a partial collision mesh.
		if (!extraction_report.complete())
		{
			log_and_throw_error(
				"Contact is enabled but {} produced an incomplete collision surface: {}. "
				"Refusing to build a partial collision mesh; choose a boundary tessellation that supports these elements "
				"(contact/collision_mesh: {{\"enabled\": true, \"tessellation_type\": \"dof\" | \"max_order\"}}), "
				"lower the element order, use a supported element type, or disable contact.",
				extraction_name, extraction_report.describe());
		}
		const int n_fe_primitives = mesh.is_volume() ? int(collision_triangles.rows()) : int(collision_edges.rows());
		if (extraction_report.n_boundary_faces > 0 && n_fe_primitives == 0)
		{
			log_and_throw_error(
				"Contact is enabled but {} produced no collision {} from {} boundary {} of the FE mesh; refusing to build an empty collision surface.",
				extraction_name, mesh.is_volume() ? "faces" : "edges", extraction_report.n_boundary_faces, mesh.is_volume() ? "faces" : "edges");
		}
		if (displacement_map_entries.empty() && num_fe_collision_vertices != num_fe_nodes)
		{
			log_and_throw_error(
				"Collision mesh construction: the boundary extraction returned {} vertex rows with an identity displacement map, but the FE space has {} nodes; the collision mesh would not match the DOF vector.",
				num_fe_collision_vertices, num_fe_nodes);
		}
		if (mesh.is_volume())
		{
			// A degenerate (zero-area) FE collision face has no normal and
			// poisons every distance it enters. It means coincident or
			// collinear boundary node positions (a degenerate input mesh, or
			// a basis whose stored node positions are not the images of its
			// reference nodes -- the Q3 hexahedral case RB-22 found and RB-23
			// repaired) -- refuse instead of failing later with "initial
			// solution has intersections".
			int degenerate = 0, first = -1;
			for (int i = 0; i < collision_triangles.rows(); ++i)
			{
				const Eigen::RowVector3d a = collision_vertices.row(collision_triangles(i, 0));
				const Eigen::RowVector3d ab = collision_vertices.row(collision_triangles(i, 1)) - a;
				const Eigen::RowVector3d ac = collision_vertices.row(collision_triangles(i, 2)) - a;
				const double scale = std::max({ab.squaredNorm(), ac.squaredNorm(), (ac - ab).squaredNorm()});
				if (!(ab.cross(ac).norm() > 1e-12 * scale))
				{
					if (first < 0)
						first = i;
					++degenerate;
				}
			}
			if (degenerate > 0)
			{
				const auto at = [&](const int v) {
					return fmt::format("[{:g}, {:g}, {:g}]", collision_vertices(v, 0), collision_vertices(v, 1), collision_vertices(v, 2));
				};
				log_and_throw_error(
					"Contact is enabled but {} produced {} degenerate (zero-area) collision faces out of {} (first: face {} on vertices {}, {}, {} at {}, {}, {}); the boundary node positions are coincident or collinear: check the input mesh for degenerate boundary faces (a basis storing node positions that are not the images of its reference nodes would show the same symptom; docs/rb-22-validation.md and docs/rb-23-validation.md).",
					extraction_name, degenerate, collision_triangles.rows(), first,
					collision_triangles(first, 0), collision_triangles(first, 1), collision_triangles(first, 2),
					at(collision_triangles(first, 0)), at(collision_triangles(first, 1)), at(collision_triangles(first, 2)));
			}
		}
		{
			// RB-22 diagnostic: proxy size and how many FE surface vertices are
			// exact node selectors (single unit entry) versus interpolated rows.
			std::vector<int> counts(num_fe_collision_vertices, 0);
			std::vector<double> single(num_fe_collision_vertices, 0.);
			for (const auto &t : displacement_map_entries)
				if (t.row() < num_fe_collision_vertices && t.value() != 0.)
				{
					++counts[t.row()];
					single[t.row()] = t.value();
				}
			int selector_rows = 0, interpolated_rows = 0;
			std::vector<bool> on_surface(num_fe_collision_vertices, false);
			for (int i = 0; i < collision_triangles.size(); ++i)
				on_surface[collision_triangles(i)] = true;
			for (int i = 0; i < collision_edges.size(); ++i)
				on_surface[collision_edges(i)] = true;
			for (int i = 0; i < num_fe_collision_vertices; ++i)
			{
				if (!on_surface[i])
					continue;
				if (displacement_map_entries.empty() || (counts[i] == 1 && single[i] == 1.))
					++selector_rows;
				else
					++interpolated_rows;
			}
			logger().debug(
				"Collision mesh from {}: {} FE surface vertices ({} exact selector rows, {} interpolated rows), {} faces, {} edges",
				extraction_name, selector_rows + interpolated_rows, selector_rows, interpolated_rows,
				collision_triangles.rows(), collision_edges.rows());
		}

		// Append the obstacles to the collision mesh
		if (obstacle.n_vertices() > 0)
		{
			utils::append_rows(collision_vertices, obstacle.v());
			utils::append_rows(collision_codim_vids, obstacle.codim_v().array() + num_fe_collision_vertices);
			utils::append_rows(collision_edges, obstacle.e().array() + num_fe_collision_vertices);
			utils::append_rows(collision_triangles, obstacle.f().array() + num_fe_collision_vertices);

			for (int i = 0; i < obstacle.n_vertices(); i++)
			{
				is_orientable_vertex.push_back(false);
				is_fixed_vertex.push_back(true);
			}

			if (!displacement_map_entries.empty())
			{
				displacement_map_entries.reserve(displacement_map_entries.size() + obstacle.n_vertices());
				for (int i = 0; i < obstacle.n_vertices(); i++)
				{
					displacement_map_entries.emplace_back(num_fe_collision_vertices + i, num_fe_nodes + i, 1.0);
				}
			}
		}

		std::vector<bool> is_on_surface = ipc::CollisionMesh::construct_is_on_surface(
			collision_vertices.rows(), collision_edges);
		for (const int vid : collision_codim_vids)
		{
			is_on_surface[vid] = true;
		}

		Eigen::SparseMatrix<double> displacement_map;
		if (!displacement_map_entries.empty())
		{
			displacement_map.resize(collision_vertices.rows(), n_bases);
			displacement_map.setFromTriplets(displacement_map_entries.begin(), displacement_map_entries.end());
		}

		collision_mesh_ = ipc::CollisionMesh(
			is_on_surface, is_orientable_vertex, is_fixed_vertex, collision_vertices, collision_edges, collision_triangles,
			displacement_map);

		collision_mesh_.can_collide = [&collision_mesh_, num_fe_collision_vertices](size_t vi, size_t vj) {
			// obstacles do not collide with other obstacles
			return collision_mesh_.to_full_vertex_id(vi) < num_fe_collision_vertices
				   || collision_mesh_.to_full_vertex_id(vj) < num_fe_collision_vertices;
		};

		collision_mesh_.init_area_jacobians();
	}

	void NonlinearElasticVarForm::build_periodic_collision_mesh()
	{
		const int dim = mesh_->dimension();
		const int n_tiles = 2;
		const int tile_count = 1 << dim;

		if (obstacle.n_vertices() != 0)
		{
			log_and_throw_error("Periodic contact does not support obstacles.");
		}

		const int n_bases = space_.n_bases;
		const json &conditions = args["boundary_conditions"]["periodic"];
		Eigen::VectorXi periodic_dof_mask = Eigen::VectorXi::Zero(n_bases);
		Eigen::VectorXi periodic_face_mask = Eigen::VectorXi::Zero(n_bases);
		Eigen::MatrixXd periodic_tile_offsets(dim, conditions.size());
		for (int i = 0; i < int(conditions.size()); ++i)
		{
			const json &condition = conditions[i];
			const std::array<int, 2> boundary_ids = {{condition["boundary_ids"][0].get<int>(),
													  condition["boundary_ids"][1].get<int>()}};
			const auto mapping = solver::PeriodicBoundaryLagrangianForm::build_mapping(
				n_bases * dim, dim, *mesh_, space_.basis_list(), boundary_.total_local_boundary,
				boundary_ids, condition.value("tolerance", 1e-5));
			periodic_tile_offsets.col(i) = mapping.translation.transpose();
			for (const int dof : mapping.boundary_dofs)
			{
				periodic_dof_mask(dof) = 1;
			}
			for (const auto &boundary : boundary_.total_local_boundary)
			{
				const auto &bases = space_.basis_list()[boundary.element_id()];
				for (int primitive = 0; primitive < boundary.size(); ++primitive)
				{
					const int primitive_id = boundary.global_primitive_id(primitive);
					for (int side = 0; side < 2; ++side)
					{
						if (mesh_->get_boundary_id(primitive_id) != boundary_ids[side])
						{
							continue;
						}
						for (const int node : bases.local_nodes_for_primitive(primitive_id, *mesh_))
						{
							for (const auto &global : bases.bases[node].global())
							{
								periodic_face_mask(global.index) |= 1 << (2 * i + side);
							}
						}
					}
				}
			}
		}

		Eigen::MatrixXd V(n_bases, dim);
		for (const auto &bs : space_.basis_list())
			for (const auto &b : bs.bases)
				for (const auto &g : b.global())
					V.row(g.index) = g.node;

		Eigen::MatrixXi primitives = dim == 2 ? collision_mesh_.edges() : collision_mesh_.faces();
		for (int entry = 0; entry < primitives.size(); ++entry)
		{
			primitives(entry) = collision_mesh_.to_full_vertex_id(primitives(entry));
			if (primitives(entry) < 0 || primitives(entry) >= n_bases)
			{
				log_and_throw_error("Periodic contact requires collision vertices to map to FE basis nodes.");
			}
		}

		Eigen::MatrixXd bbox(V.cols(), 2);
		bbox.col(0) = V.colwise().minCoeff();
		bbox.col(1) = V.colwise().maxCoeff();

		// Exclude artificial cell cuts, not physical faces whose vertices lie on different periodic boundaries.
		{
			std::vector<int> ind;
			for (int primitive = 0; primitive < primitives.rows(); ++primitive)
			{
				int common_faces = periodic_face_mask(primitives(primitive, 0));
				for (int corner = 1; corner < primitives.cols(); ++corner)
				{
					common_faces &= periodic_face_mask(primitives(primitive, corner));
				}
				if (common_faces == 0)
				{
					ind.push_back(primitive);
				}
			}

			primitives = primitives(ind, Eigen::all).eval();
		}

		Eigen::MatrixXd Vtmp(V.rows() * tile_count, dim);
		Eigen::MatrixXi tiled_primitives(primitives.rows() * tile_count, primitives.cols());

		if (periodic_tile_offsets.rows() != dim || periodic_tile_offsets.cols() != dim
			|| Eigen::FullPivLU<Eigen::MatrixXd>(periodic_tile_offsets).rank() != dim)
			log_and_throw_error("Periodic contact requires {} linearly independent periodic boundary pairs", dim);
		const Eigen::MatrixXd &tile_offset = periodic_tile_offsets;

		for (int tile = 0; tile < tile_count; ++tile)
		{
			Eigen::VectorXd block_id(dim);
			for (int axis = 0; axis < dim; ++axis)
			{
				block_id(axis) = (tile >> (dim - axis - 1)) % n_tiles;
			}
			Vtmp.middleRows(tile * V.rows(), V.rows()) = V.rowwise() + (tile_offset * block_id).transpose();
			tiled_primitives.middleRows(tile * primitives.rows(), primitives.rows()) = primitives.array() + tile * V.rows();
		}

		// clean duplicated vertices
		Eigen::VectorXi indices;
		{
			std::vector<int> tmp;
			for (int i = 0; i < V.rows(); i++)
			{
				if (periodic_dof_mask(i))
					tmp.push_back(i);
			}

			indices.resize(tmp.size() * tile_count);
			for (int i = 0; i < tile_count; i++)
			{
				indices.segment(i * tmp.size(), tmp.size()) = Eigen::Map<Eigen::VectorXi, Eigen::Unaligned>(tmp.data(), tmp.size());
				indices.segment(i * tmp.size(), tmp.size()).array() += i * V.rows();
			}
		}

		Eigen::VectorXi potentially_duplicate_mask(Vtmp.rows());
		potentially_duplicate_mask.setZero();
		potentially_duplicate_mask(indices).array() = 1;

		Eigen::MatrixXd candidates = Vtmp(indices, Eigen::all);

		Eigen::VectorXi SVI;
		std::vector<int> SVJ;
		SVI.setConstant(Vtmp.rows(), -1);
		int id = 0;
		double relative_tolerance = 1e-5;
		for (const json &condition : conditions)
			relative_tolerance = std::max(relative_tolerance, condition.value("tolerance", 1e-5));
		const double eps = (bbox.col(1) - bbox.col(0)).maxCoeff() * relative_tolerance;
		for (int i = 0; i < Vtmp.rows(); i++)
		{
			if (SVI[i] < 0)
			{
				SVI[i] = id;
				SVJ.push_back(i);
				if (potentially_duplicate_mask(i))
				{
					Eigen::VectorXd diffs = (candidates.rowwise() - Vtmp.row(i)).rowwise().norm();
					for (int j = 0; j < diffs.size(); j++)
						if (diffs(j) < eps)
							SVI[indices[j]] = id;
				}
				id++;
			}
		}

		const Eigen::MatrixXd Vnew = Vtmp(SVJ, Eigen::all);
		for (int entry = 0; entry < tiled_primitives.size(); ++entry)
		{
			tiled_primitives(entry) = SVI(tiled_primitives(entry));
		}
		Eigen::MatrixXi Enew;
		Eigen::MatrixXi boundary_triangles(0, 3);
		if (dim == 3)
		{
			boundary_triangles = std::move(tiled_primitives);
			igl::edges(boundary_triangles, Enew);
		}
		else
		{
			Enew = std::move(tiled_primitives);
		}

		std::vector<bool> is_on_surface = ipc::CollisionMesh::construct_is_on_surface(Vnew.rows(), Enew);

		Eigen::SparseMatrix<double> displacement_map;
		periodic_collision_mesh_ = ipc::CollisionMesh(is_on_surface,
													  std::vector<bool>(Vnew.rows(), false),
													  Vnew,
													  Enew,
													  boundary_triangles,
													  displacement_map);

		periodic_collision_mesh_.init_area_jacobians();

		periodic_collision_mesh_to_basis_.setConstant(Vnew.rows(), -1);
		for (int i = 0; i < V.rows(); i++)
			for (int j = 0; j < tile_count; j++)
				periodic_collision_mesh_to_basis_(SVI[j * V.rows() + i]) = i;

		if (periodic_collision_mesh_to_basis_.maxCoeff() + 1 != V.rows())
			log_and_throw_error("Failed to tile mesh!");
	}

	std::shared_ptr<assembler::PressureAssembler> NonlinearElasticVarForm::build_pressure_assembler() const
	{
		const int size = problem->is_scalar() ? 1 : mesh_->dimension();

		return std::make_shared<assembler::PressureAssembler>(
			*primary_assembler_, *mesh_, obstacle,
			boundary_.local_pressure_boundary,
			boundary_.local_pressure_cavity,
			boundary_.boundary_nodes,
			elastic_primitive_to_node(), elastic_node_to_primitive(),
			space_.n_bases, size, space_.basis_list(), space_.geometry_basis_list(), *problem);
	}

	void NonlinearElasticStaticVarForm::solve_problem(
		Eigen::MatrixXd &sol,
		const InitialConditionOverride *initial_condition_override,
		const ForwardStepCallback &post_step)
	{
		assert((!initial_condition_override || (initial_condition_override->velocity.size() == 0 && initial_condition_override->acceleration.size() == 0))
			   && "Static elasticity does not accept initial velocity or acceleration overrides");

		stats.spectrum.setZero();

		igl::Timer timer;
		timer.start();
		logger().info("Solving {}", primary_assembler_->name());

		{
			POLYFEM_SCOPED_TIMER("Setup RHS");

			if (initial_condition_override && initial_condition_override->solution.size() != 0)
				initial_solution(sol, initial_condition_override);
			else if (sol.size() <= 0)
				initial_solution(sol, initial_condition_override);

			if (initial_condition_override && initial_condition_override->solution.size() != 0)
				assert(sol.cols() == 1 && "Static initial solution override must have exactly one column");
			else if (sol.cols() != 1)
				log_and_throw_error("Static elasticity requires exactly one initial solution column.");
		}
		if (has_macro_strain())
		{
			Eigen::VectorXd extended_solution = init_homogenization_solve(sol, 0.0, initial_condition_override);
			solve_homogenization_step(0, 0.0, extended_solution, sol, post_step);
		}
		else
		{
			init_solve(sol, 1.0, initial_condition_override);

			solve_tensor_nonlinear(0, sol, true);
			// RB-06: the solve is accepted; a failure from here on is a
			// publication failure of an accepted solve, not a failed attempt.
			if (failure_injection_.matches(solver::FailureInjection::Phase::BeforePublication, 0))
				failure_injection_.raise("static solve, before the step callback and the state output");
			if (post_step)
				post_step(0, sol);
		}

		timer.stop();
		timings.solving_time = timer.getElapsedTime();
		logger().info(" took {}s", timings.solving_time);
	}

	/// RB-06: the per-run writers and counters the staged time loop shares.
	struct NonlinearElasticTransientVarForm::TransientRun
	{
		igl::Timer timer;
		std::unique_ptr<io::EnergyCSVWriter> energy_csv;
		std::unique_ptr<io::RuntimeStatsCSVWriter> stats_csv;
		int save_i = 0;
		double forward_solve_time = 0;
	};

	NonlinearElasticTransientVarForm::NonlinearElasticTransientVarForm(const io::ResourceIO &resources)
		: NonlinearElasticVarForm(resources)
	{
	}
	NonlinearElasticTransientVarForm::~NonlinearElasticTransientVarForm() = default;

	void NonlinearElasticTransientVarForm::solve_problem(
		Eigen::MatrixXd &sol,
		const InitialConditionOverride *initial_condition_override,
		const ForwardStepCallback &post_step)
	{
		if (has_macro_strain())
		{
			igl::Timer timer;
			timer.start();
			if (sol.size() == 0 || (initial_condition_override && initial_condition_override->solution.size() != 0))
				initial_solution(sol, initial_condition_override);
			if (sol.cols() > 1)
				sol.conservativeResize(Eigen::NoChange, 1);
			Eigen::VectorXd extended_solution = init_homogenization_solve(sol, t0, initial_condition_override);
			for (int step = checkpoint_reader_ ? 1 : 0; step <= time_steps; ++step)
			{
				const double time = t0 + step * dt;
				solve_homogenization_step(step, time, extended_solution, sol, post_step);
				save_timestep(time, step, t0, dt, sol);
				solve_data_.update_barrier_stiffness(sol);
				logger().info("{}/{}  t={}", step, time_steps, time);
				notify_time_step(step, time_steps, t0, dt);
				save_elastic_step_state(t0, dt, step, sol, nullptr);
			}
			timer.stop();
			timings.solving_time = timer.getElapsedTime();
			logger().info(" took {}s", timings.solving_time);
			return;
		}
		begin_transient_run(sol, initial_condition_override, post_step);
		for (int t = 1; t <= time_steps; ++t)
		{
			// A failed attempt restores the last accepted state and rethrows:
			// nothing of this step is published, the history does not advance
			// and the run stops with a named failure (RB-08: no retry).
			solve_transient_step(t, sol, post_step);
			advance_transient_step(t, sol);
		}
		end_transient_run();
	}

	void NonlinearElasticTransientVarForm::begin_transient_run(
		Eigen::MatrixXd &sol,
		const InitialConditionOverride *initial_condition_override,
		const ForwardStepCallback &post_step)
	{
		const bool save_stats = args["output"]["stats"];
		stats.spectrum.setZero();

		transient_run_ = std::make_unique<TransientRun>();
		TransientRun &run = *transient_run_;
		run.timer.start();
		logger().info("Solving {}", primary_assembler_->name());

		{
			POLYFEM_SCOPED_TIMER("Setup RHS");

			if (initial_condition_override && initial_condition_override->solution.size() != 0)
				initial_solution(sol, initial_condition_override);
			else if (sol.size() <= 0)
				initial_solution(sol, initial_condition_override);

			if (sol.cols() > 1) // ignore previous solutions
				sol.conservativeResize(Eigen::NoChange, 1);
		}

		init_solve(sol, t0 + dt, initial_condition_override);
		configure_coefficient_diagnostics(0, "initial_state_after_setup");
		if (post_step)
			post_step(0, sol);

		// Write the total energy to a CSV file
		if (save_stats)
		{
			logger().debug("Saving nl stats to {} and {}", resolve_output_path("energy.csv"), resolve_output_path("stats.csv"));
			run.energy_csv = std::make_unique<io::EnergyCSVWriter>(resolve_output_path("energy.csv"), solve_data_);
			const io::OutputSpace space = output_space();
			run.stats_csv = std::make_unique<io::RuntimeStatsCSVWriter>(
				resolve_output_path("stats.csv"),
				space_.n_bases,
				space.mesh ? space.mesh->n_elements() : 0,
				t0, dt);
		}

		// Save the initial solution
		if (run.energy_csv)
			run.energy_csv->write(run.save_i, sol);
		save_timestep(t0, 0, t0, dt, sol);

		run.save_i++;
	}

	void NonlinearElasticTransientVarForm::solve_transient_step(const int t, Eigen::MatrixXd &sol, const ForwardStepCallback &post_step)
	{
		assert(transient_run_ && "begin_transient_run must precede the steps");
		TransientRun &run = *transient_run_;
		run.forward_solve_time = 0;
		{
			POLYFEM_SCOPED_TIMER(run.forward_solve_time);
			solve_tensor_nonlinear(t, sol, true);
		}
		// RB-06: from here on the solve is accepted (RB-04 recording boundary);
		// a failure below is a publication failure of an accepted solve. The
		// step callback fires only for an accepted solve, so no caller ever
		// hears of a failed attempt as a completed step.
		if (failure_injection_.matches(solver::FailureInjection::Phase::BeforePublication, t))
			failure_injection_.raise("transient step, before the step callback and the step's outputs");
		if (post_step)
			post_step(t, sol);

		// Always save the solution for consistency
		if (run.energy_csv)
			run.energy_csv->write(run.save_i, sol);
		save_timestep(t0 + dt * t, t, t0, dt, sol);
		run.save_i++;
		if (failure_injection_.matches(solver::FailureInjection::Phase::AfterPublication, t))
			failure_injection_.raise("transient step, after the step's outputs and before the history advances");
	}

	void NonlinearElasticTransientVarForm::advance_transient_step(const int t, Eigen::MatrixXd &sol)
	{
		assert(transient_run_ && "begin_transient_run must precede the steps");
		TransientRun &run = *transient_run_;
		const double remeshing_time = 0, global_relaxation_time = 0;
		{
			POLYFEM_SCOPED_TIMER("Update quantities");
			configure_coefficient_diagnostics(t, "between_steps_after_endpoint");

			if (solve_data_.time_integrator)
				solve_data_.time_integrator->update_quantities(sol);
			// RBR-01: from here on the accepted solution is the history head.
			output_time_phase_ = OutputTimePhase::HistoryHead;

			solve_data_.nl_problem->update_quantities(t0 + (t + 1) * dt, sol);

			solve_data_.update_dt();
			solve_data_.update_barrier_stiffness(sol);
		}

		logger().info("{}/{}  t={}", t, time_steps, t0 + dt * t);
		notify_time_step(t, time_steps, t0, dt);

		save_elastic_step_state(t0, dt, t, sol, solve_data_.time_integrator.get());
		if (run.stats_csv)
			run.stats_csv->write(t, run.forward_solve_time, remeshing_time, global_relaxation_time);
	}

	void NonlinearElasticTransientVarForm::end_transient_run()
	{
		assert(transient_run_ && "begin_transient_run must precede end_transient_run");
		TransientRun &run = *transient_run_;
		run.timer.stop();
		timings.solving_time = run.timer.getElapsedTime();
		logger().info(" took {}s", timings.solving_time);
		transient_run_.reset();
	}

	void NonlinearElasticVarForm::init_forms(const json &args, const int dim, Eigen::MatrixXd &sol, const double t)
	{
		damping_assembler_ = std::make_shared<assembler::ViscousDamping>();
		set_materials(*damping_assembler_, mesh_->dimension());

		elasticity_pressure_assembler = build_pressure_assembler();

		// for backward solve
		damping_prev_assembler_ = std::make_shared<assembler::ViscousDampingPrev>();
		set_materials(*damping_prev_assembler_, mesh_->dimension());

		const ElementInversionCheck check_inversion = args["solver"]["advanced"]["check_inversion"];

		// Opt-in (docs/clamped-contacts-20260928.md): semi_implicit
		// clamped_contacts = exclude_collisions filters candidates whose
		// primitives are all Dirichlet-clamped out of the collision set (and
		// CCD) through IPC's vertex filter; any vertex pair with a free vertex
		// keeps a candidate. Default: every primitive may collide.
		if (is_contact_enabled() && args["solver"]["contact"]["barrier_stiffness"].is_string()
			&& args["solver"]["contact"]["barrier_stiffness"].get<std::string>() == "semi_implicit"
			&& solver::BarrierContactForm::parse_clamped_contacts(args["solver"]["contact"]["semi_implicit"])
				   == solver::BarrierContactForm::ClampedContacts::ExcludeCollisions)
		{
			const std::vector<bool> clamped = solver::BarrierContactForm::clamped_collision_vertices(
				collision_mesh_, boundary_.boundary_nodes, mesh_->dimension());
			collision_mesh_.can_collide &= solver::BarrierContactForm::clamped_collision_filter(clamped);
			logger().info("Clamped contacts excluded from the collision set: {} of {} collision vertices are Dirichlet-clamped",
						  std::count(clamped.begin(), clamped.end(), true), clamped.size());
		}

		// NOTE: some stuff are legacy and hardcoded to be off
		forms = solve_data_.init_forms(
			// General
			units,
			resources_,
			dim, t, space_.space_in_node_to_node,
			// Elastic form
			space_.n_bases, *space_.bases, space_.geometry_basis_list(), *primary_assembler_, ass_vals_cache_, mass_ass_vals_cache_, args["solver"]["advanced"]["jacobian_threshold"], check_inversion,
			args["solver"]["advanced"]["conservative_max_iter"],
			// Body form
			0, boundary_.boundary_nodes, boundary_.local_boundary,
			boundary_.local_neumann_boundary,
			elastic_boundary_samples(), rhs_, sol, mass_assembler_->density(),
			// Pressure form
			boundary_.local_pressure_boundary, boundary_.local_pressure_cavity, elasticity_pressure_assembler,
			// Inertia form
			args.value("/time/quasistatic"_json_pointer, true), mass_,
			damping_assembler_->is_valid() ? damping_assembler_ : nullptr,
			// Lagged regularization form
			args["solver"]["advanced"]["lagged_regularization_weight"],
			args["solver"]["advanced"]["lagged_regularization_iterations"],
			// Augmented lagrangian form
			obstacle.ndof(), args["constraints"]["hard"], args["constraints"]["soft"], args["constraints"]["zero_mean"],
			// Contact form
			args["contact"]["enabled"],
			args["contact"]["periodic"] ? periodic_collision_mesh_ : collision_mesh_, args["contact"]["dhat"],
			avg_mass_, args["contact"]["use_convergent_formulation"] ? bool(args["contact"]["use_area_weighting"]) : false,
			args["contact"]["use_convergent_formulation"] ? bool(args["contact"]["use_improved_max_operator"]) : false,
			args["contact"]["use_convergent_formulation"] ? bool(args["contact"]["use_physical_barrier"]) : false,
			args["contact"]["collision_set_type"].get<std::string>(),
			args["contact"]["skip_obstacles"].get<bool>(),
			args["contact"]["barrier"].get<std::string>(),
			args["solver"]["contact"]["barrier_stiffness"],
			args["solver"]["contact"]["initial_barrier_stiffness"],
			args["solver"]["contact"]["semi_implicit"],
			args["solver"]["contact"]["dhat_epsilon_scale"],
			args["solver"]["contact"]["CCD"]["broad_phase"],
			args["solver"]["contact"]["CCD"]["tolerance"],
			args["solver"]["contact"]["CCD"]["max_iterations"],
			false,
			// Smooth Contact Form
			args["contact"]["use_gcp_formulation"],
			args["contact"]["alpha_t"],
			args["contact"]["alpha_n"],
			args["contact"]["use_adaptive_dhat"],
			args["contact"]["min_distance_ratio"],
			// ESP contact form
			args["contact"]["use_esp_formulation"],
			args["contact"]["esp_params"],
			// Normal Adhesion Form
			args["contact"]["adhesion"]["adhesion_enabled"],
			args["contact"]["adhesion"]["dhat_p"],
			args["contact"]["adhesion"]["dhat_a"],
			args["contact"]["adhesion"]["adhesion_strength"],
			// Tangential Adhesion Form
			args["contact"]["adhesion"]["tangential_adhesion_coefficient"],
			args["contact"]["adhesion"]["epsa"],
			args["solver"]["contact"]["tangential_adhesion_iterations"],
			// Homogenization
			macro_strain_constraint_,
			// Periodic contact
			args["contact"]["periodic"], periodic_collision_mesh_to_basis_,
			// Friction form
			args["contact"]["friction_coefficient"],
			args["contact"]["epsv"],
			args["solver"]["contact"]["friction_iterations"],
			// Rayleigh damping form
			args["solver"]["rayleigh_damping"],

			// BC AL lumping
			args["solver"]["augmented_lagrangian"]["lumping"],

			// Boundary-ID periodic constraints
			mesh_.get(), &boundary_.total_local_boundary,
			args["boundary_conditions"]["periodic"], /*fe_space_id=*/-1);

		for (const auto &form : forms)
			form->set_output_dir(output_path);

		if (solve_data_.contact_form != nullptr)
		{
			solve_data_.contact_form->save_ccd_debug_meshes = args["output"]["advanced"]["save_ccd_debug_meshes"];
			solve_data_.contact_form->apply_resource_limits(solver::resource_limits_from_args(args["solver"]["contact"]["CCD"]));
		}
	}

	/// Return the initial extended solution [periodic displacement fluctuation | flatten(G)].
	Eigen::VectorXd NonlinearElasticVarForm::init_homogenization_solve(
		Eigen::MatrixXd &solution,
		const double time,
		const InitialConditionOverride *initial_condition_override)
	{
		assert(has_macro_strain());
		forms.clear();
		solve_data_ = solver::SolveData();
		// Retain the RHS assembler so rebuilding forms also retains the Dirichlet constraints that remove translation modes.
		solve_data_.rhs_assembler = rhs_assembler_;
		displacement_gradient_.resize(0, 0);
		macro_strain_constraint_ = assembler::MacroStrainValue();
		macro_strain_constraint_.init(
			mesh_->dimension(), args["constraints"]["macro_displacement_gradient"], resources_);
		init_solve_data(solution, time, "", initial_condition_override);

		for (const auto &[name, form] : solve_data_.named_forms())
		{
			if (name == "augmented_lagrangian")
			{
				form->set_weight(0);
				form->disable();
			}
		}

		// See chap 3.4 of https://dl.acm.org/doi/10.1145/3687765.
		// Since rotation does not affect elastic behavior, enforce symmetry of macro strain tensor G.
		bool solve_symmetric_macro_strain = false;
		const Eigen::VectorXi &fixed_entries = macro_strain_constraint_.get_fixed_entry();
		const int dim = mesh_->dimension();
		for (int i = 0; i < dim && !solve_symmetric_macro_strain; ++i)
		{
			for (int j = 0; j < i; ++j)
			{
				const bool ij_fixed = std::find(
										  fixed_entries.data(), fixed_entries.data() + fixed_entries.size(), i + j * dim)
									  != fixed_entries.data() + fixed_entries.size();
				const bool ji_fixed = std::find(
										  fixed_entries.data(), fixed_entries.data() + fixed_entries.size(), j + i * dim)
									  != fixed_entries.data() + fixed_entries.size();
				if (!ij_fixed && !ji_fixed)
					solve_symmetric_macro_strain = true;
			}
		}

		double characteristic_length = args["solver"]["advanced"]["characteristic_length"];
		if (characteristic_length <= 0)
		{
			RowVectorNd min, max;
			mesh_->bounding_box(min, max);
			characteristic_length = (max - min).norm();
		}
		double characteristic_force_density = args["solver"]["advanced"]["characteristic_force_density"];
		if (characteristic_force_density <= 0)
			characteristic_force_density = 10000;

		const int ndof = space_.n_bases * dim;
		auto homo_problem = std::make_shared<solver::NLHomoProblem>(
			ndof, macro_strain_constraint_, space_.n_bases, space_.mesh_nodes,
			time, forms, solve_data_.al_form, solve_symmetric_macro_strain,
			polysolve::linear::Solver::create(args["solver"]["linear"], logger()),
			characteristic_length, characteristic_force_density, pure_mass_, dim);
		if (solve_data_.periodic_contact_form)
			homo_problem->add_form(solve_data_.periodic_contact_form);
		if (solve_data_.strain_al_lagr_form)
			homo_problem->add_form(solve_data_.strain_al_lagr_form);

		solve_data_.nl_problem = homo_problem;
		const Eigen::VectorXd initial_reduced = Eigen::VectorXd::Zero(
			homo_problem->reduced_size() + homo_problem->macro_reduced_size());
		homo_problem->init(initial_reduced);
		homo_problem->update_quantities(time, initial_reduced);
		stats.solver_info = json::array();

		if (checkpoint_reader_)
		{
			const auto &reader = checkpoint_reader_->get();
			const std::string group = "/checkpoint/state/fork/macro_strain";
			if (!reader.exists(group) || reader.read_integer_attribute(group, "layout_version") != 1)
				log_and_throw_error("Macro-strain checkpoint is missing supported macro history.");
			if (checkpoint_reorder_enabled())
				log_and_throw_error("Macro-strain checkpoint history requires input.checkpoint.reorder=false.");
			const Eigen::MatrixXd gradient = reader.read_matrix(group + "/gradient");
			const Eigen::MatrixXd multipliers = reader.read_matrix(group + "/multipliers");
			if (gradient.rows() != dim || gradient.cols() != dim || !gradient.allFinite()
				|| multipliers.cols() != 1 || multipliers.rows() != solve_data_.strain_al_lagr_form->lagrange_multipliers().size() || !multipliers.allFinite())
				log_and_throw_error("Macro-strain checkpoint gradient or multiplier dimensions/values are invalid.");
			const Eigen::VectorXd prescribed = utils::flatten(macro_strain_constraint_.eval(time));
			const Eigen::VectorXd saved = utils::flatten(gradient);
			for (int i = 0; i < fixed_entries.size(); ++i)
				if (std::abs(saved(fixed_entries(i)) - prescribed(fixed_entries(i))) > 1e-12 * std::max(1.0, std::abs(prescribed(fixed_entries(i)))))
					log_and_throw_error("Macro-strain checkpoint gradient contradicts prescribed components at the saved time.");
			if (reader.exists(group + "/periodic_contact") != bool(solve_data_.periodic_contact_form))
				log_and_throw_error("Macro-strain checkpoint periodic-contact owner mismatch.");
			Eigen::VectorXd extended(ndof + dim * dim);
			extended.head(ndof) = solution - io::Evaluator::generate_linear_field(space_.n_bases, space_.mesh_nodes, gradient);
			extended.tail(dim * dim) = utils::flatten(gradient);
			homo_problem->set_fixed_entry(fixed_entries);
			const Eigen::VectorXd reduced = homo_problem->extended_to_reduced(extended);
			homo_problem->init(reduced);
			homo_problem->update_quantities(time, reduced);
			homo_problem->solution_changed(reduced);
			restore_checkpoint_form_state(solution);
			solve_data_.strain_al_lagr_form->set_lagrange_multipliers(multipliers.col(0));
			solve_data_.strain_al_lagr_form->disable();
			if (solve_data_.periodic_contact_form && !solve_data_.periodic_contact_form->deserialize_checkpoint(reader, group + "/periodic_contact", extended))
				log_and_throw_error("Macro-strain checkpoint periodic-contact history is incomplete.");
			displacement_gradient_ = gradient;
			return extended;
		}

		if (!initial_condition_override || initial_condition_override->displacement_gradient.size() == 0)
		{
			return Eigen::VectorXd::Zero(ndof + dim * dim);
		}

		const Eigen::MatrixXd &gradient = initial_condition_override->displacement_gradient;
		Eigen::VectorXd extended(ndof + dim * dim);
		// The continuation state stores total displacement; the homogenization unknown stores u - G X.
		extended.head(ndof) = solution - io::Evaluator::generate_linear_field(space_.n_bases, space_.mesh_nodes, gradient);
		extended.tail(dim * dim) = utils::flatten(gradient);
		return extended;
	}

	void NonlinearElasticVarForm::solve_homogenization_step(
		const int step,
		const double time,
		Eigen::VectorXd &extended_solution,
		Eigen::MatrixXd &solution,
		const ForwardStepCallback &post_step)
	{

		// Approach the prescribed macro strain with AL, then eliminate fixed macro components to enforce it exactly.

		auto homo_problem = std::dynamic_pointer_cast<solver::NLHomoProblem>(solve_data_.nl_problem);
		assert(homo_problem && solve_data_.strain_al_lagr_form);

		const int dim = mesh_->dimension();
		if (extended_solution.size() == 0)
			extended_solution.setZero(homo_problem->full_size() + dim * dim);
		assert(extended_solution.size() == homo_problem->full_size() + dim * dim);
		const Eigen::VectorXd saved_extended = extended_solution;
		const Eigen::MatrixXd saved_solution = solution;
		const Eigen::MatrixXd saved_gradient = displacement_gradient_;
		const auto snapshot = homo_problem->save_state();
		try
		{

			const Eigen::VectorXi &fixed_entries = macro_strain_constraint_.get_fixed_entry();
			homo_problem->set_fixed_entry({});

			auto lagrangian_form = solve_data_.strain_al_lagr_form;
			lagrangian_form->enable();
			Eigen::VectorXd reduced_solution = homo_problem->extended_to_reduced(extended_solution);
			homo_problem->update_quantities(time, reduced_solution);
			reduced_solution = homo_problem->extended_to_reduced(extended_solution);
			const Eigen::VectorXd initial_solution = reduced_solution;
			const Eigen::VectorXi fixed_indices = fixed_entries.array() + homo_problem->full_size();
			const Eigen::VectorXd fixed_values =
				utils::flatten(macro_strain_constraint_.eval(time))(fixed_entries);
			const double initial_error = lagrangian_form->compute_error(extended_solution);

			double al_weight = args["solver"]["augmented_lagrangian"]["initial_weight"];
			const double max_weight = args["solver"]["augmented_lagrangian"]["max_weight"];
			const double eta_tolerance = args["solver"]["augmented_lagrangian"]["eta"];
			const double scaling = args["solver"]["augmented_lagrangian"]["scaling"];
			lagrangian_form->set_initial_weight(al_weight);
			homo_problem->init(reduced_solution);
			homo_problem->solution_changed(reduced_solution);

			// Adjust the initial AL weight so that negative-gradient descent points toward the prescribed macro strain.
			while (initial_error > 0 && al_weight < max_weight && scaling > 1)
			{
				Eigen::VectorXd gradient;
				homo_problem->gradient(reduced_solution, gradient);
				const Eigen::VectorXd macro_gradient = utils::flatten(homo_problem->reduced_to_disp_grad(gradient, true));
				if ((macro_gradient(fixed_entries).array() * (extended_solution(fixed_indices) - fixed_values).array()).minCoeff() >= 0)
					break;
				al_weight = std::min(al_weight * scaling, max_weight);
				lagrangian_form->set_initial_weight(al_weight);
			}
			logger().debug("Macro-strain AL initial penalty: {}", al_weight);

			// Try enforcing the prescribed macro strain exactly to check whether the projection is feasible.
			extended_solution(fixed_indices) = fixed_values;
			Eigen::VectorXd constrained_solution = homo_problem->extended_to_reduced(extended_solution);
			homo_problem->line_search_begin(reduced_solution, constrained_solution);
			bool force_al_solve = true;

			// AL supplies a feasible starting point for the exact constrained solve.
			// Once projection is feasible, eliminate the fixed macro components rather
			// than continuing to minimize a different, softly constrained problem.
			while (force_al_solve
				   || !std::isfinite(homo_problem->value(constrained_solution))
				   || !homo_problem->is_step_valid(reduced_solution, constrained_solution)
				   || !homo_problem->is_step_collision_free(reduced_solution, constrained_solution))
			{
				force_al_solve = false;
				homo_problem->line_search_end();
				// Apply any penalty increase from the previous iteration before minimizing again.
				lagrangian_form->set_initial_weight(al_weight);
				homo_problem->init(reduced_solution);
				auto nonlinear_solver = polysolve::nonlinear::Solver::create(
					args["solver"]["augmented_lagrangian"]["nonlinear"],
					args["solver"]["linear"], units.characteristic_length(), logger());
				homo_problem->normalize_forms();
				nonlinear_solver->minimize(*homo_problem, reduced_solution);

				extended_solution = homo_problem->reduced_to_extended(reduced_solution);
				const double current_error = lagrangian_form->compute_error(extended_solution);
				const double eta = initial_error > 0 ? 1 - std::sqrt(current_error / initial_error) : 1;
				logger().debug("Macro-strain AL penalty {}, squared error {}, progress {}", al_weight, current_error, eta);
				if (eta < eta_tolerance && al_weight < max_weight)
					al_weight = std::min(al_weight * scaling, max_weight);
				else
					lagrangian_form->update_lagrangian(extended_solution, al_weight);
				if (eta <= 0)
					reduced_solution = initial_solution;

				extended_solution(fixed_indices) = fixed_values;
				constrained_solution = homo_problem->extended_to_reduced(extended_solution);
				homo_problem->line_search_begin(reduced_solution, constrained_solution);
			}
			homo_problem->line_search_end();
			lagrangian_form->disable();

			if (failure_injection_.matches(solver::FailureInjection::Phase::AfterAL, step))
				failure_injection_.raise("macro-strain solve after AL, before reduced solve");

			homo_problem->set_fixed_entry(fixed_entries);
			reduced_solution = homo_problem->extended_to_reduced(extended_solution);
			homo_problem->init(reduced_solution);
			auto nonlinear_solver = polysolve::nonlinear::Solver::create(
				args["solver"]["nonlinear"], args["solver"]["linear"],
				units.characteristic_length(), logger());
			homo_problem->normalize_forms();
			nonlinear_solver->minimize(*homo_problem, reduced_solution);

			extended_solution = homo_problem->reduced_to_extended(reduced_solution);
			displacement_gradient_ = homo_problem->reduced_to_disp_grad(reduced_solution);
			solution = homo_problem->reduced_to_full(reduced_solution);
		}
		catch (...)
		{
			extended_solution = saved_extended;
			solution = saved_solution;
			displacement_gradient_ = saved_gradient;
			homo_problem->restore_state(*snapshot, saved_extended);
			throw;
		}
		if (failure_injection_.matches(solver::FailureInjection::Phase::BeforePublication, step))
			failure_injection_.raise("macro-strain solve, before the step callback and output");

		if (post_step)
			post_step(step, solution);
	}
	void NonlinearElasticVarForm::init_solve(
		Eigen::MatrixXd &sol,
		const double t,
		const InitialConditionOverride *initial_condition_override)
	{
		init_solve_data(sol, t, "", initial_condition_override);

		double characteristic_length = 0;
		if (args["solver"]["advanced"]["characteristic_length"] > 0)
		{
			characteristic_length = args["solver"]["advanced"]["characteristic_length"];
		}
		else
		{
			RowVectorNd min, max;
			mesh_->bounding_box(min, max);
			characteristic_length = (max - min).norm();
		}

		double characteristic_force_density = 0;
		if (args["solver"]["advanced"]["characteristic_force_density"] <= 0)
		{
			logger().warn("No user-specified force density was provided, defaulting to 10000.");
			characteristic_force_density = 10000;
		}
		else
		{
			characteristic_force_density = args["solver"]["advanced"]["characteristic_force_density"];
		}

		const int ndof = space_.n_bases * mesh_->dimension();
		solve_data_.nl_problem = std::make_shared<solver::NLProblem>(
			ndof, t, forms, solve_data_.al_form,
			polysolve::linear::Solver::create(args["solver"]["linear"], logger()),
			characteristic_length, characteristic_force_density, pure_mass_, mesh_->dimension());
		solve_data_.nl_problem->init(sol);
		solve_data_.nl_problem->update_quantities(t, sol);

		stats.solver_info = json::array();
		// Restore only after forms, lag sets and the nonlinear problem exist.
		// Shared by static and transient checkpoint entry points.
		restore_checkpoint_form_state(sol);
	}

	void NonlinearElasticVarForm::init_solve_data(
		Eigen::MatrixXd &sol,
		const double t,
		const std::string &state_prefix,
		const InitialConditionOverride *initial_condition_override)
	{
		assert(sol.cols() == 1);
		assert(!problem->is_scalar()); // tensor

		// FIXME
		//  if (optimization_enabled != solver::CacheLevel::None)
		//  {
		//  	if (initial_sol_update.size() == ndof())
		//  		sol = initial_sol_update;
		//  	else
		//  		initial_sol_update = sol;
		//  }

		// --------------------------------------------------------------------
		// Check for initial intersections
		if (args["contact"]["enabled"])
		{
			POLYFEM_SCOPED_TIMER("Check for initial intersections");

			const Eigen::MatrixXd displaced = collision_mesh_.displace_vertices(
				utils::unflatten(sol, mesh_->dimension()));

			if (ipc::has_intersections(collision_mesh_, displaced, ipc::create_broad_phase(args["solver"]["contact"]["CCD"]["broad_phase"]).get()))
			{
				io::OBJWriter::write(
					resolve_output_path("intersection.obj"), displaced,
					collision_mesh_.edges(), collision_mesh_.faces());
				log_and_throw_error("Unable to solve, initial solution has intersections!");
			}
		}

		// --------------------------------------------------------------------

		if (problem->is_time_dependent() && !has_macro_strain())
		{
			POLYFEM_SCOPED_TIMER("Initialize time integrator");
			solve_data_.time_integrator = ImplicitTimeIntegrator::construct_time_integrator(args["time"]["integrator"]);

			Eigen::MatrixXd solution, velocity, acceleration;
			initial_solution(solution, initial_condition_override, state_prefix); // Reload this because we need all previous solutions
			solution.col(0) = sol;                                                // Make sure the current solution is the same as `sol`
			assert(solution.rows() == sol.size());
			initial_velocity(velocity, initial_condition_override, state_prefix);
			assert(velocity.rows() == sol.size());
			initial_acceleration(acceleration, initial_condition_override, state_prefix);
			assert(acceleration.rows() == sol.size());
			if (solution.cols() != velocity.cols() || solution.cols() != acceleration.cols())
			{
				log_and_throw_error(
					"Incompatible initial-condition history for transient solve: "
					"solution has {} columns, velocity has {}, acceleration has {}.",
					solution.cols(), velocity.cols(), acceleration.cols());
			}

			solve_data_.time_integrator->init(solution, velocity, acceleration, dt);
			restore_checkpoint_integrator(
				solve_data_.time_integrator, "/checkpoint/state/primary_integrator", dt,
				"primary", space_, mesh_->dimension());
			assert(solve_data_.time_integrator != nullptr && "Transient nonlinear elasticity requires an initialized time integrator");
		}
		else
		{
			solve_data_.time_integrator = nullptr;
		}
		// The first output describes the current history head. The forms
		// initialized below may already be prepared for the next step.
		output_time_phase_ = solve_data_.time_integrator ? OutputTimePhase::InitialHistoryHead : OutputTimePhase::HistoryHead;

		// --------------------------------------------------------------------
		// Initialize forms

		// --------------------------------------------------------------------
		// Initialize nonlinear problems

		init_forms(args, mesh_->dimension(), sol, t);
		failure_injection_ = solver::FailureInjection::from_args(args["solver"]["advanced"]);
		if (run_manifest_)
			run_manifest_->record_model(manifest_model_description());

		if (pure_mass_.size() == 0)
			pure_mass_assembler_->assemble(mesh_->is_volume(), space_.n_bases, space_.basis_list(), space_.geometry_basis_list(), pure_mass_ass_vals_cache_, 0, pure_mass_, true);
	}

	void NonlinearElasticVarForm::prepare_for_embedding()
	{
		prepare();
	}

	void NonlinearElasticVarForm::initial_solution_for_embedding(
		Eigen::MatrixXd &solution, const std::string &state_prefix) const
	{
		initial_solution(solution, nullptr, state_prefix);
		if (solution.cols() > 1)
			solution.conservativeResize(Eigen::NoChange, 1);
	}

	void NonlinearElasticVarForm::init_forms_for_embedding(
		Eigen::MatrixXd &solution, const double t, const std::string &state_prefix)
	{
		prepare();
		init_solve_data(solution, t, state_prefix);
	}

	void NonlinearElasticVarForm::advance_for_embedding(const Eigen::VectorXd &solution)
	{
		assert(solve_data_.time_integrator);
		solve_data_.time_integrator->update_quantities(solution);
		output_time_phase_ = OutputTimePhase::HistoryHead; // RBR-01: the embedding saves after this advance
		solve_data_.update_dt();
	}

	void NonlinearElasticVarForm::update_barrier_stiffness_for_embedding(
		const Eigen::VectorXd &solution)
	{
		solve_data_.update_barrier_stiffness(solution);
	}

	bool NonlinearElasticVarForm::save_timestep_for_embedding(
		const double time, const int step, const double dt,
		const Eigen::MatrixXd &solution, paraviewo::VTMWriter &vtm,
		const std::string &block_prefix, io::OutGeometryData::WriteJobs *writes) const
	{
		return save_timestep_to_vtm(time, step, dt, solution, vtm, block_prefix, writes);
	}

	int NonlinearElasticVarForm::embedding_ndof() const
	{
		return mesh_ ? space_.n_bases * mesh_->dimension() : 0;
	}

	void NonlinearElasticVarForm::solve_tensor_nonlinear(
		const int step,
		Eigen::MatrixXd &sol,
		const bool init_lagging)
	{
		const auto diagnostic_start_time = std::chrono::steady_clock::now();
		const bool diagnostics_enabled = args["output"].value("physical_diagnostics", false);
		configure_coefficient_diagnostics(step, "initialization");
		if (diagnostics_enabled)
			ensure_diagnostic_run_id();
		const Eigen::VectorXd diagnostic_start = diagnostics_enabled ? Eigen::VectorXd(sol) : Eigen::VectorXd();

		// RB-06 step transaction. Everything below may change the solution
		// vector and the forms' attempt state (contact snapshot, trim and
		// memo, friction lag, AL multipliers and weights, lagged fields, the
		// problem's coordinate mode). The rollback point captures all of it
		// before the first mutation; a failed attempt puts it back before
		// the failure is rethrown, so the caller's solution and every form
		// equal the last accepted state (verified by the fingerprint below),
		// the failed iterate survives only in the diagnostic records, and no
		// success callback or output of this step ever fires. The time
		// integrator's history is not touched by an attempt (it advances
		// between steps) and is checked, not restored. In-memory only: the
		// files of earlier accepted steps are untouched either way. This is
		// not a retry (RB-08): the failure still ends the run.
		struct RollbackPoint
		{
			Eigen::VectorXd solution;
			std::unique_ptr<solver::FullNLProblem::SavedState> state;
			json fingerprint;
			OutputTimePhase output_time_phase = OutputTimePhase::HistoryHead;
		} rollback_point;
		{
			double capture_seconds = 0;
			{
				POLYFEM_SCOPED_TIMER(capture_seconds);
				rollback_point.solution = sol;
				rollback_point.state = solve_data_.nl_problem->save_state();
				rollback_point.output_time_phase = output_time_phase_;
				rollback_point.fingerprint = attempt_state_fingerprint(rollback_point.solution);
			}
			logger().debug("Rollback point of step {} captured in {:g} s", step, capture_seconds);
		}
		// RBR-01: every output of this attempt (subsolve sequences, the step
		// callback, the step's frame) describes an endpoint of the current
		// step against the previous step's history; the between-steps advance
		// moves the phase back to the head, and so does a rollback.
		output_time_phase_ = OutputTimePhase::CurrentStepBeforeAdvance;
		std::string diagnostic_phase = "initialization";
		json diagnostic_termination = {{"unavailable_reason", "No completed subsolve"}};
		json diagnostic_lagging = {{"state", "not reached"}};
		const auto observe_friction = [&]() -> json {
			try
			{
				const auto &friction = solve_data_.friction_form;
				if (!friction || !friction->enabled())
					return {{"unavailable_reason", "No enabled friction form"}};
				const double scale = solve_data_.time_integrator ? solve_data_.time_integrator->acceleration_scaling() : 1;
				if (!(scale > 0) || !std::isfinite(scale))
					return {{"unavailable_reason", "Invalid acceleration scaling"}};
				Eigen::VectorXd g;
				friction->first_derivative(sol, g);
				g /= scale;
				if (!g.allFinite())
					return {{"unavailable_reason", "Nonfinite friction gradient"}};
				return {{"gradient_force_units", std::vector<double>(g.data(), g.data() + g.size())},
						{"scope", "Frozen friction gradient at the returned full coordinates on the indicated side of the final lag update"}};
			}
			catch (const std::exception &e)
			{
				return {{"unavailable_reason", e.what()}};
			}
		};

		// RB-04 remainder: passive attempt observation. The iteration observer
		// sees every trial sweep handed to the contact broad phase, the forms'
		// step bound, every line-search validity trial and every accepted
		// iterate, in full coordinates; it writes the opt-in
		// solver-attempts.jsonl stream and retains what the endpoint record
		// needs (attempt summary, last proposal, a failed attempt's last
		// internal iterate). It cannot alter the solve.
		constexpr double NaN = std::numeric_limits<double>::quiet_NaN();
		struct AttemptObservation
		{
			std::ofstream stream;
			int minimize_index = 0, accepted_iterations = 0, rejected_proposals = 0, feasibility_checks = 0;
			int line_search_truncated = 0, step_bound_limited = 0;
			int validity_checks = 0, validity_rejections = 0, stall_retunes = 0;
			int aborted_proposals = 0; ///< RB-05: proposals whose line search an exception abandoned
			// Pending proposal of the current iteration.
			bool has_proposal = false;
			size_t proposal_builds = 0;         ///< completed broad-phase builds when the proposal was observed
			Eigen::VectorXd proposal_x0, trial; ///< trial = x1 - x0 of the sweep handed to the broad phase
			double trial_norm = 0, trial_linf = 0, step_bound = std::numeric_limits<double>::quiet_NaN();
			int iteration_validity_checks = 0, iteration_validity_rejections = 0;
			// The validity trials of a line search, counted at its end: those
			// observed after it (the finite-energy stage of the next direction,
			// when the search failed) belong to the next proposal.
			bool line_search_ended = false;
			int ended_validity_checks = 0, ended_validity_rejections = 0;
			// BFGS audit stage 3: a growing line search lengthens its sweep
			// inside the same iteration. The pending extension becomes the
			// trial once its StepBound prices it; one that is never priced
			// was refused and leaves the priced trial in place.
			double unextended_trial_norm = 0;
			int extensions = 0, extension_builds = 0, extensions_refused = 0;
			bool pending_extension = false;
			size_t extension_builds_before = 0;
			Eigen::VectorXd extension_x0, extension_trial;
			int line_search_extensions = 0; ///< over the attempt: priced extensions
			// Last accepted iterate.
			bool has_iterate = false;
			Eigen::VectorXd iterate;
			int iterate_iteration = -1, iterate_minimize_index = 0;
			json last_proposal;
		} attempts;
		json diagnostic_observations = json::object();
		const auto finite_or_null = [](double v) { return std::isfinite(v) ? json(v) : json(nullptr); };
		const auto info_number = [](const json *info, const char *key) {
			return info && info->contains(key) && (*info)[key].is_number() ? (*info)[key].get<double>() : std::numeric_limits<double>::quiet_NaN();
		};
		// BFGS audit stage 4: PolySolve's opt-in per-iteration diagnostics
		// (solver/nonlinear/advanced/iteration_diagnostics) ride in the same
		// solver info as the energy and the gradient norm. Null when that
		// option is off, which is the default.
		const auto solver_diagnostics = [](const json *info) -> json {
			if (info && info->contains("iteration_diagnostics") && (*info)["iteration_diagnostics"].is_object())
				return (*info)["iteration_diagnostics"];
			return nullptr;
		};
		const auto trial_json = [&]() -> json {
			return {{"norm", attempts.trial_norm}, {"linf", attempts.trial_linf}, {"step_bound", finite_or_null(attempts.step_bound)}, {"validity_checks", attempts.iteration_validity_checks}, {"validity_rejections", attempts.iteration_validity_rejections}, {"extensions", attempts.extensions}, {"extension_builds", attempts.extension_builds}, {"extensions_refused", attempts.extensions_refused}, {"unextended_norm", attempts.unextended_trial_norm}, {"scope", "Sweep handed to the contact broad phase after the finite-energy stage, lengthened by each priced extension of a growing line search (unextended_norm is the first sweep); step_bound is the forms' inversion/CCD fraction of it"}};
		};
		// Settles an extension at the next observation: whether the broad
		// phase completed its rebuild, and whether a StepBound priced it.
		const auto resolve_extension = [&](const bool priced) {
			if (!attempts.pending_extension)
				return;
			attempts.pending_extension = false;
			if (solve_data_.contact_form && solve_data_.contact_form->candidate_statistics().builds > attempts.extension_builds_before)
				++attempts.extension_builds;
			if (!priced)
			{
				++attempts.extensions_refused;
				return;
			}
			attempts.proposal_x0 = attempts.extension_x0;
			attempts.trial = attempts.extension_trial;
			attempts.trial_norm = attempts.trial.norm();
			attempts.trial_linf = attempts.trial.size() ? attempts.trial.lpNorm<Eigen::Infinity>() : 0;
			++attempts.extensions;
			++attempts.line_search_extensions;
		};
		// PolySolve's solver info at post_step holds the objective and gradient
		// norm of the iterate the direction was computed from (x0), not of
		// the accepted point; the start row carries the start energy only.
		const auto write_attempt = [&](const std::string &kind, int iteration, const json &trial, const json &accepted, double energy, double grad_norm, const json &solver = json(nullptr)) {
			if (!attempts.stream.is_open())
				return;
			const json row = {{"schema", io::schemas::SOLVER_ATTEMPT}, {"version", io::schemas::SOLVER_ATTEMPT_VERSION}, {"run_id", diagnostic_run_id_}, {"step", step}, {"phase", diagnostic_phase}, {"minimize_index", attempts.minimize_index}, {"iteration", iteration}, {"kind", kind}, {"trial", trial}, {"accepted", accepted}, {"energy_objective_at_x0", finite_or_null(energy)}, {"gradient_norm_objective_at_x0", finite_or_null(grad_norm)}, {"solver", solver}, {"units", "internal length; objective units at the iterate the proposal was computed from; Euclidean/Linf norms over full node-major DOFs"}};
			// Flushed per row: an uncaught solver exception terminates the
			// process without unwinding, so a buffered stream would lose the
			// failed attempt's history.
			attempts.stream << row.dump() << std::endl;
		};
		// A pending proposal with a step bound that no accepted iterate
		// followed was rejected by the line search; one without a step bound
		// was an ALSolver feasibility check, not a Newton proposal.
		const auto flush_pending_proposal = [&]() {
			resolve_extension(false);
			if (!attempts.has_proposal)
				return;
			if (std::isfinite(attempts.step_bound))
			{
				const int checks = attempts.line_search_ended ? attempts.ended_validity_checks : attempts.iteration_validity_checks;
				const int rejections = attempts.line_search_ended ? attempts.ended_validity_rejections : attempts.iteration_validity_rejections;
				json trial = trial_json();
				trial["validity_checks"] = checks;
				trial["validity_rejections"] = rejections;
				++attempts.rejected_proposals;
				write_attempt("rejected", attempts.has_iterate ? attempts.iterate_iteration : 0, trial, nullptr, NaN, NaN);
				// Counted once: what remains is the next proposal's.
				attempts.iteration_validity_checks -= checks;
				attempts.iteration_validity_rejections -= rejections;
			}
			else
				++attempts.feasibility_checks;
			attempts.has_proposal = false;
			attempts.line_search_ended = false;
		};
		if (auto contact = solve_data_.contact_form)
			contact->reset_candidate_statistics();
		if (diagnostics_enabled && solve_data_.nl_problem)
		{
			attempts.stream.open(resolve_output_path("solver-attempts.jsonl"), std::ios::app);
			if (!attempts.stream)
				logger().warn("Could not open solver-attempts.jsonl; attempt stream disabled for step {}", step);
			solve_data_.nl_problem->set_iteration_observer([&](const solver::IterationObservation &o) {
				using Kind = solver::IterationObservation::Kind;
				if (o.kind != Kind::StepBound)
					resolve_extension(false);
				switch (o.kind)
				{
				case Kind::Validity:
					// Trials of a feasibility check (proposal without a step bound) are not line-search trials.
					if (attempts.has_proposal && !std::isfinite(attempts.step_bound))
						break;
					++attempts.validity_checks;
					++attempts.iteration_validity_checks;
					if (!o.valid)
					{
						++attempts.validity_rejections;
						++attempts.iteration_validity_rejections;
					}
					break;
				case Kind::Proposal:
					flush_pending_proposal();
					attempts.has_proposal = true;
					attempts.proposal_builds = solve_data_.contact_form ? solve_data_.contact_form->candidate_statistics().builds : 0;
					attempts.proposal_x0 = *o.x0;
					attempts.trial = *o.x1 - *o.x0;
					attempts.trial_norm = attempts.trial.norm();
					attempts.trial_linf = attempts.trial.size() ? attempts.trial.lpNorm<Eigen::Infinity>() : 0;
					attempts.step_bound = NaN;
					attempts.unextended_trial_norm = attempts.trial_norm;
					attempts.extensions = attempts.extension_builds = attempts.extensions_refused = 0;
					break;
				case Kind::Extension:
					// Only a line search in progress (a priced proposal) can
					// grow; anything else is read as a proposal of its own.
					if (!attempts.has_proposal || !std::isfinite(attempts.step_bound))
					{
						flush_pending_proposal();
						attempts.has_proposal = true;
						attempts.proposal_builds = solve_data_.contact_form ? solve_data_.contact_form->candidate_statistics().builds : 0;
						attempts.proposal_x0 = *o.x0;
						attempts.trial = *o.x1 - *o.x0;
						attempts.trial_norm = attempts.trial.norm();
						attempts.trial_linf = attempts.trial.size() ? attempts.trial.lpNorm<Eigen::Infinity>() : 0;
						attempts.step_bound = NaN;
						attempts.unextended_trial_norm = attempts.trial_norm;
						attempts.extensions = attempts.extension_builds = attempts.extensions_refused = 0;
						break;
					}
					attempts.pending_extension = true;
					attempts.extension_builds_before = solve_data_.contact_form ? solve_data_.contact_form->candidate_statistics().builds : 0;
					attempts.extension_x0 = *o.x0;
					attempts.extension_trial = *o.x1 - *o.x0;
					break;
				case Kind::StepBound:
					// Of the extended sweep when it prices an extension.
					resolve_extension(true);
					attempts.step_bound = o.step_bound;
					break;
				case Kind::LineSearchEnd:
					// A real line search ends before its accepted iterate is
					// reported; only a feasibility check is closed here.
					if (attempts.has_proposal && !std::isfinite(attempts.step_bound))
						flush_pending_proposal();
					else if (attempts.has_proposal)
					{
						attempts.line_search_ended = true;
						attempts.ended_validity_checks = attempts.iteration_validity_checks;
						attempts.ended_validity_rejections = attempts.iteration_validity_rejections;
					}
					break;
				case Kind::Accepted:
				{
					const double energy = info_number(o.solver_info, "energy");
					const double grad_norm = info_number(o.solver_info, "gradNorm");
					// PolySolve reports its start point with status NotStarted.
					// A proposal still pending then was abandoned by a minimize
					// that failed (a line search that failed on its last
					// strategy, which a stall restart caught); it is not the
					// predecessor of this point.
					const bool minimize_start = o.solver_info && o.solver_info->contains("status")
												&& (*o.solver_info)["status"] == json(polysolve::nonlinear::Status::NotStarted);
					if (attempts.has_proposal && (!std::isfinite(attempts.step_bound) || minimize_start))
						flush_pending_proposal();
					if (!attempts.has_proposal)
					{
						// PolySolve reports the start point before its first
						// iteration; its gradient is not evaluated yet.
						++attempts.minimize_index;
						attempts.iteration_validity_checks = attempts.iteration_validity_rejections = 0;
						attempts.iterate_iteration = 0;
						write_attempt("start", 0, nullptr, nullptr, energy, NaN);
					}
					else
					{
						// o.iteration counts the iterations completed before this update.
						const int iteration = o.iteration + 1;
						const Eigen::VectorXd dx = *o.x1 - attempts.proposal_x0;
						const double fraction = attempts.trial_norm > 0 ? dx.dot(attempts.trial) / (attempts.trial_norm * attempts.trial_norm) : NaN;
						const json trial = trial_json();
						const json accepted = {{"fraction_of_trial", finite_or_null(fraction)}, {"norm", dx.norm()}, {"linf", dx.size() ? dx.lpNorm<Eigen::Infinity>() : 0}};
						// Backtracking beyond the forms' bound is a line-search
						// truncation; stopping at the bound is the bound's doing.
						if (std::isfinite(attempts.step_bound) && attempts.step_bound < 1)
							++attempts.step_bound_limited;
						if (std::isfinite(fraction) && std::isfinite(attempts.step_bound) && fraction < attempts.step_bound * (1 - 1e-12))
							++attempts.line_search_truncated;
						attempts.last_proposal = {{"trial_norm", attempts.trial_norm}, {"trial_linf", attempts.trial_linf}, {"step_bound", finite_or_null(attempts.step_bound)}, {"accepted_fraction_of_trial", finite_or_null(fraction)}, {"accepted_norm", dx.norm()}, {"iteration", iteration}, {"minimize_index", attempts.minimize_index}, {"scope", "Last Newton proposal accepted before this record; the per-iteration stream is solver-attempts.jsonl"}};
						++attempts.accepted_iterations;
						write_attempt("accepted", iteration, trial, accepted, energy, grad_norm, solver_diagnostics(o.solver_info));
						attempts.has_proposal = false;
						attempts.line_search_ended = false;
						attempts.iteration_validity_checks = attempts.iteration_validity_rejections = 0;
						attempts.iterate_iteration = iteration;
					}
					attempts.has_iterate = true;
					attempts.iterate = *o.x1;
					attempts.iterate_minimize_index = attempts.minimize_index;
					break;
				}
				}
			});
			// Barrier energy of the start coordinates under the production
			// coefficient state at solve start: for the first accepted step of
			// this process it is B(x_0; theta_0) of the retuning convention.
			if (auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form); barrier && barrier->enabled())
			{
				try
				{
					const double scale = solve_data_.time_integrator ? solve_data_.time_integrator->acceleration_scaling() : 1;
					if (!(scale > 0) || !std::isfinite(scale))
						throw std::runtime_error("Invalid acceleration scaling");
					const double energy = barrier->diagnostic_snapshot(diagnostic_start).value(diagnostic_start) / scale;
					if (!std::isfinite(energy))
						throw std::runtime_error("Nonfinite barrier energy");
					diagnostic_observations["barrier_energy_at_solve_start"] = {{"value", energy}, {"scope", "Start coordinates evaluated with the production coefficient state at solve start (private snapshot); physical energy units"}};
					if (!trajectory_accounting_.has_previous_endpoint)
					{
						trajectory_accounting_.previous_endpoint_barrier_energy = energy;
						trajectory_accounting_.previous_endpoint_barrier_energy_available = true;
					}
				}
				catch (const std::exception &e)
				{
					diagnostic_observations["barrier_energy_at_solve_start"] = {{"value", nullptr}, {"unavailable_reason", e.what()}};
				}
			}
		}
		// Clears the observer before the locals it captures are destroyed
		// (declared after them, so destroyed first), on every exit path.
		struct ObserverGuard
		{
			std::shared_ptr<solver::NLProblem> problem;
			~ObserverGuard()
			{
				if (problem)
					problem->set_iteration_observer(nullptr);
			}
		} observer_guard{diagnostics_enabled ? solve_data_.nl_problem : nullptr};

		// RB-06 test hook: an injected failure at an accepted Newton iterate
		// of an AL subsolve or of the reduced solve (solver/advanced/
		// failure_injection). Cleared on every exit path.
		struct FaultGuard
		{
			std::shared_ptr<solver::NLProblem> problem;
			~FaultGuard()
			{
				if (problem)
					problem->set_post_step_fault(nullptr);
			}
		} fault_guard{failure_injection_.phase == solver::FailureInjection::Phase::ALSubsolve
							  || failure_injection_.phase == solver::FailureInjection::Phase::Reduced
						  ? solve_data_.nl_problem
						  : nullptr};
		if (fault_guard.problem)
		{
			fault_guard.problem->set_post_step_fault([this, step, &diagnostic_phase](const int iteration, const Eigen::VectorXd &) {
				const auto at = diagnostic_phase == "augmented_lagrangian" ? solver::FailureInjection::Phase::ALSubsolve
								: diagnostic_phase == "reduced"            ? solver::FailureInjection::Phase::Reduced
																		   : solver::FailureInjection::Phase::None;
				if (at != solver::FailureInjection::Phase::None && failure_injection_.matches(at, step, iteration))
					failure_injection_.raise(fmt::format("accepted Newton iterate {} of the {} solve", iteration, diagnostic_phase));
			});
		}

		const auto emit_diagnostics = [&](const std::string &outcome, const std::string &error = "") {
			// RB-12: the manifest's step record, for every outcome, before the
			// opt-in RB-04 record (which may be disabled).
			record_manifest_step(step, outcome, diagnostic_phase, diagnostic_termination, diagnostic_lagging,
								 attempts.stall_retunes,
								 std::chrono::duration<double>(std::chrono::steady_clock::now() - diagnostic_start_time).count(), error,
								 outcome == "accepted" ? Eigen::VectorXd(sol) : Eigen::VectorXd());
			// The next record's history accumulation starts here, written
			// or not (a failed attempt's rollback restores the solve start's).
			if (auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form))
				barrier->reset_history_sensitivity();
			try
			{
				flush_pending_proposal();
				json observations = diagnostic_observations;
				json candidates = nullptr;
				if (auto contact = solve_data_.contact_form)
				{
					const auto &stats = contact->candidate_statistics();
					candidates = {{"builds", stats.builds}, {"last", stats.last}, {"max", stats.max}};
					// RB-05: the broad phase's intermediate buffers, when measured.
					if (stats.intermediates_measured)
						candidates["intermediates"] = {{"cell_items_last", stats.last_cell_items}, {"cell_items_max", stats.max_cell_items}, {"candidate_emissions_last", stats.last_candidate_emissions}, {"candidate_emissions_max", stats.max_candidate_emissions}, {"scope", "Hash-grid (box, cell) items per build and pre-filter pair emissions per build (emissions counted only while solver.contact.CCD.resource_limits is enabled, otherwise 0)"}};
					else
						candidates["intermediates"] = nullptr;
				}
				observations["summary"] = {{"minimize_calls", attempts.minimize_index}, {"accepted_iterations", attempts.accepted_iterations}, {"rejected_proposals", attempts.rejected_proposals}, {"aborted_proposals", attempts.aborted_proposals}, {"feasibility_checks", attempts.feasibility_checks}, {"line_search_truncated", attempts.line_search_truncated}, {"step_bound_limited", attempts.step_bound_limited}, {"validity_checks", attempts.validity_checks}, {"validity_rejections", attempts.validity_rejections}, {"stall_retunes", attempts.stall_retunes}, {"line_search_extensions", attempts.line_search_extensions}, {"broad_phase_candidates", candidates}, {"scope", "All PolySolve minimize calls of this attempt (AL, reduced, lagging); restarts and AL weights are in termination and the coefficient-event stream"}};
				if (attempts.last_proposal.is_object())
					observations["proposed_displacement"] = attempts.last_proposal;
				if (outcome != "accepted" && attempts.has_iterate && attempts.iterate.allFinite())
					observations["last_internal_iterate"] = {{"value", std::vector<double>(attempts.iterate.data(), attempts.iterate.data() + attempts.iterate.size())},
															 {"iteration", attempts.iterate_iteration},
															 {"minimize_index", attempts.iterate_minimize_index},
															 {"scope", "Last accepted Newton iterate observed inside the failed attempt, full coordinates; not the retained caller coordinates and not a restored accepted state. Its objective history is in solver-attempts.jsonl"}};
				write_physical_diagnostics(step, sol, diagnostic_start, outcome, diagnostic_phase,
										   diagnostic_termination, diagnostic_lagging, observations,
										   std::chrono::duration<double>(std::chrono::steady_clock::now() - diagnostic_start_time).count(), error);
			}
			catch (const std::exception &e)
			{
				logger().warn("Physical diagnostic emission failed: {}", e.what());
			}
		};
		try
		{
			assert(solve_data_.nl_problem != nullptr && "Nonlinear forms must initialize the nonlinear problem before solving");
			solver::NLProblem &nl_problem = *(solve_data_.nl_problem);

			assert(sol.size() == rhs_.size());

			if (nl_problem.uses_lagging())
			{
				if (init_lagging)
				{
					POLYFEM_SCOPED_TIMER("Initializing lagging");
					nl_problem.init_lagging(sol);
				}
				logger().info("Lagging iteration 1:");
			}

			save_subsolve(0, step, sol);

			std::shared_ptr<polysolve::nonlinear::Solver> nl_solver =
				polysolve::nonlinear::Solver::create(args["solver"]["augmented_lagrangian"]["nonlinear"], args["solver"]["linear"], units.characteristic_length(), logger());

			// Heuristic initializer from the weighted elastic Hessian only.
			// This is not a curvature bound relative to the BC metric: inertia,
			// other forms and coupling are omitted. The numeric floor 1 is
			// expressed in internal objective/displacement-squared units.
			double initial_al_weight;
			if (args["solver"]["augmented_lagrangian"]["initial_weight"].is_string())
			{
				assert(args["solver"]["augmented_lagrangian"]["initial_weight"] == "hessian_scaled");
				if (solve_data_.elastic_form == nullptr)
					log_and_throw_error("augmented_lagrangian/initial_weight=\"hessian_scaled\" requires an elastic form!");

				StiffnessMatrix elastic_hessian;
				solve_data_.elastic_form->second_derivative(sol, elastic_hessian);
				double max_entry = 0;
				for (int k = 0; k < elastic_hessian.outerSize(); ++k)
					for (StiffnessMatrix::InnerIterator it(elastic_hessian, k); it; ++it)
						max_entry = std::max(max_entry, std::abs(it.value()));

				const double multiplier = args["solver"]["augmented_lagrangian"]["initial_weight_multiplier"];
				initial_al_weight = std::max(multiplier * max_entry, 1.0);
				logger().info("Using hessian-scaled initial AL weight: {:g} (max |H| = {:g})", initial_al_weight, max_entry);
			}
			else
				initial_al_weight = args["solver"]["augmented_lagrangian"]["initial_weight"];

			// Stall detection: restart the nonlinear solve with retuned barrier
			// stiffness when the line search collapses (semi-implicit mode only).
			solver::StallRestartOptions stall_opts;
			std::function<bool(const Eigen::VectorXd &)> on_stall = nullptr;
			if (auto barrier_form = std::dynamic_pointer_cast<solver::BarrierContactForm>(solve_data_.contact_form);
				barrier_form != nullptr && barrier_form->uses_semi_implicit_stiffness())
			{
				const json &restart_opts = args["solver"]["contact"]["semi_implicit"]["restart"];
				stall_opts = solver::StallRestartOptions::from_json(restart_opts);

				const double stall_trim_factor = restart_opts["stall_trim_factor"];
				on_stall = [this, barrier_form, stall_trim_factor, step, &attempts](const Eigen::VectorXd &x) {
					++attempts.stall_retunes;
					const bool retuned = barrier_form->retune_on_stall(x, stall_trim_factor);
					// RB-06 test hook: a failure between a coefficient
					// correction and the equilibrium solve that would use it.
					if (failure_injection_.matches(solver::FailureInjection::Phase::AfterStallRetune, step))
						failure_injection_.raise("stall restart hook, after the barrier stiffness retune");
					return retuned;
				};
			}

			// Open item D8 (solver/advanced/stall_restart): stall restarts for
			// every solve without the semi-implicit retune; the remedy forces
			// PSD projection for the rest of the step.
			bool general_stall_restarts = false, stall_force_psd = false;
			if (on_stall == nullptr && args["solver"]["advanced"]["stall_restart"]["enabled"].get<bool>())
			{
				const json &general_restart = args["solver"]["advanced"]["stall_restart"];
				stall_opts = solver::StallRestartOptions::from_json(general_restart);
				general_stall_restarts = true;
				stall_force_psd = general_restart["remedy"].get<std::string>() == "force_psd_projection";
			}

			ALSolver al_solver(
				solve_data_.al_form,
				initial_al_weight,
				args["solver"]["augmented_lagrangian"]["scaling"],
				args["solver"]["augmented_lagrangian"]["max_weight"],
				args["solver"]["augmented_lagrangian"]["eta"],
				[&](const Eigen::VectorXd &x) {
					this->solve_data_.update_barrier_stiffness(sol);
				},
				stall_opts, on_stall);
			// RB-07: opt-in AL pass budget / stagnation exit (off by default).
			al_solver.set_budget(solver::ALBudgetOptions::from_json(args["solver"]["augmented_lagrangian"]));
			// Line-search failure recovery for every solve without stall
			// restarts (solver/advanced/line_search_failure_restarts).
			if (general_stall_restarts)
				al_solver.enable_general_stall_restarts(stall_force_psd);
			al_solver.set_line_search_failure_recovery(
				args["solver"]["advanced"]["line_search_failure_restarts"].get<int>(),
				solver::SolveData::classic_stiffness_recalibration(solve_data_));

			al_solver.post_subsolve = [&](const double al_weight) {
				diagnostic_termination = al_solver.info();
				stats.solver_info.push_back(
					{{"type", al_weight > 0 ? "al" : "rc"},
					 {"t", step},
					 {"info", al_solver.info()}});
				if (al_weight > 0)
					stats.solver_info.back()["weight"] = al_weight;
				save_subsolve(stats.solver_info.size(), step, sol);
			};

			Eigen::MatrixXd prev_sol = sol;
			diagnostic_phase = "augmented_lagrangian";
			configure_coefficient_diagnostics(step, diagnostic_phase);
			try
			{
				al_solver.solve_al(nl_problem, sol,
								   args["solver"]["augmented_lagrangian"]["nonlinear"], args["solver"]["linear"], units.characteristic_length());
			}
			catch (const solver::ALBudgetExhausted &e)
			{
				// RB-07: the stage's reason and pass history travel with the
				// subsolve state into the failure record and the manifest.
				diagnostic_termination = al_solver.info();
				diagnostic_termination["al_stagnation"] = e.details();
				throw;
			}
			catch (...)
			{
				diagnostic_termination = al_solver.info();
				throw;
			}
			// RB-06 test hook: a failure between the feasibility stage and
			// the reduced solve (the AL multipliers, weights and any stall
			// retune of that stage are then attempt state to roll back).
			if (failure_injection_.matches(solver::FailureInjection::Phase::AfterAL, step))
				failure_injection_.raise("after the augmented-Lagrangian stage, before the reduced solve");

			diagnostic_phase = "reduced";
			configure_coefficient_diagnostics(step, diagnostic_phase);
			try
			{
				al_solver.solve_reduced(nl_problem, sol,
										args["solver"]["nonlinear"], args["solver"]["linear"], units.characteristic_length());
			}
			catch (...)
			{
				diagnostic_termination = al_solver.info();
				throw;
			}

			if (args["space"]["advanced"]["count_flipped_els_continuous"])
			{
				const auto invalidList = utils::count_invalid(mesh_->dimension(), space_.basis_list(), space_.geometry_basis_list(), sol);
				logger().debug("Flipped elements (cnt {}) : {}", invalidList.size(), invalidList);
			}

			const double lagging_tol = args["solver"]["contact"].value("friction_convergence_tol", 1e-2) * units.characteristic_length();

			bool lagging_converged = !nl_problem.uses_lagging();
			diagnostic_lagging = {{"state", lagging_converged ? "not applicable" : "pending"}};
			for (int lag_i = 1; !lagging_converged; lag_i++)
			{
				Eigen::VectorXd tmp_sol = nl_problem.full_to_reduced(sol);

				diagnostic_phase = "lagging";
				configure_coefficient_diagnostics(step, diagnostic_phase);
				const json friction_before = diagnostics_enabled ? observe_friction() : json();
				nl_problem.update_lagging(tmp_sol, lag_i);
				// RB-06 test hook: a failure right after the friction lag was
				// rebuilt at the returned coordinates.
				if (failure_injection_.matches(solver::FailureInjection::Phase::Lagging, step, lag_i))
					failure_injection_.raise(fmt::format("lagging iteration {}, after the lag update", lag_i));

				Eigen::VectorXd grad;
				nl_problem.gradient(tmp_sol, grad);
				diagnostic_lagging = {{"iteration", lag_i}, {"updated_lag_residual_norm_objective", grad.norm()}, {"tolerance", lagging_tol}, {"state", "not converged"}};
				if (diagnostics_enabled)
				{
					diagnostic_lagging["friction_before_update"] = friction_before;
					diagnostic_lagging["friction_after_update"] = observe_friction();
				}
				const double delta_x_norm = (prev_sol - sol).lpNorm<Eigen::Infinity>();
				logger().debug("Lagging convergence grad_norm={:g} tol={:g} (||Δx||={:g})", grad.norm(), lagging_tol, delta_x_norm);
				if (grad.norm() <= lagging_tol)
				{
					logger().info(
						"Lagging converged in {:d} iteration(s) (grad_norm={:g} tol={:g})",
						lag_i, grad.norm(), lagging_tol);
					diagnostic_lagging["state"] = "converged";
					lagging_converged = true;
					break;
				}

				if (delta_x_norm <= 1e-12)
				{
					logger().warn(
						"Lagging produced tiny update between iterations {:d} and {:d} (grad_norm={:g} grad_tol={:g} ||Δx||={:g} Δx_tol={:g}); stopping early",
						lag_i - 1, lag_i, grad.norm(), lagging_tol, delta_x_norm, 1e-6);
					lagging_converged = false;
					break;
				}

				if (lag_i >= nl_problem.max_lagging_iterations())
				{
					logger().warn(
						"Lagging failed to converge with {:d} iteration(s) (grad_norm={:g} tol={:g})",
						lag_i, grad.norm(), lagging_tol);
					lagging_converged = false;
					break;
				}

				logger().info("Lagging iteration {:d}:", lag_i + 1);
				nl_problem.init(sol);
				solve_data_.update_barrier_stiffness(sol);
				nl_problem.normalize_forms();
				nl_solver->minimize(nl_problem, tmp_sol);
				diagnostic_termination = nl_solver->info();
				record_nonlinear_stop(*nl_solver, diagnostic_termination);
				nl_problem.finish();
				prev_sol = sol;
				sol = nl_problem.reduced_to_full(tmp_sol);

				stats.solver_info.push_back(
					{{"type", "rc"},
					 {"t", step},
					 {"lag_i", lag_i},
					 {"info", diagnostic_termination}});
				save_subsolve(stats.solver_info.size(), step, sol);
			}
			diagnostic_phase = "returned_endpoint";
			emit_diagnostics("accepted");
		}
		catch (const std::exception &e)
		{
			diagnostic_termination = {{"exception", e.what()}, {"subsolve_state_at_failure", diagnostic_termination}};
			// RB-05: a proposal still pending when the attempt fails was neither
			// accepted nor rejected -- an exception abandoned its line search
			// (a broad-phase resource failure, an allocation failure). Record
			// it with its trial norms and whether the broad phase completed
			// its build, instead of letting the flush misfile it.
			resolve_extension(false);
			if (attempts.has_proposal)
			{
				json trial = trial_json();
				trial["broad_phase_built"] = solve_data_.contact_form && solve_data_.contact_form->candidate_statistics().builds > attempts.proposal_builds;
				write_attempt("aborted", attempts.has_iterate ? attempts.iterate_iteration : 0, trial, nullptr, NaN, NaN);
				++attempts.aborted_proposals;
				attempts.has_proposal = false;
			}
			// RB-06: the failure record keeps the RB-04 contract -- the
			// retained caller coordinates with the attempt's form state, i.e.
			// what the failed attempt left behind -- and announces the rollback
			// that follows it; the manifest's step record then carries the
			// rollback's verification.
			diagnostic_observations["rollback"] = {
				{"performed", "after this record"},
				{"restores", "the solution vector, every form's attempt state (Form::save_state: contact snapshot, trim and memo, swept candidates, friction lag, AL multipliers and weights, lagged fields, form weights/scales/enabled flags) and the problem's coordinate mode, all captured at solve start"},
				{"not_restored", "the time-integration history (not touched by an attempt; checked), diagnostic event counters (monotonic), files of earlier accepted steps (untouched either way)"},
				{"verification", "run-manifest.json steps[].rollback (fingerprint equality after the restore) and the log"}};
			emit_diagnostics("failed_attempt", e.what());
			json rollback = {{"performed", false}, {"verified", false}};
			try
			{
				solve_data_.nl_problem->restore_state(*rollback_point.state, rollback_point.solution);
				sol = rollback_point.solution;
				output_time_phase_ = rollback_point.output_time_phase;
				rollback["performed"] = true;
				const json after = attempt_state_fingerprint(sol);
				rollback["verified"] = after == rollback_point.fingerprint;
				if (rollback["verified"].get<bool>())
					logger().warn(
						"Step {}: the failed attempt was rolled back; the solution and the forms are at the last accepted state again (verified). The failed iterate is kept only in the diagnostic records. Failure: {}",
						step, e.what());
				else
				{
					rollback["fingerprint_at_capture"] = rollback_point.fingerprint;
					rollback["fingerprint_after_restore"] = after;
					logger().error(
						"Step {}: the failed attempt was rolled back but the restored state does not match the state captured at solve start (see run-manifest.json steps[].rollback); a member of a form's attempt state is not covered by Form::save_state",
						step);
				}
			}
			catch (const std::exception &restore_error)
			{
				rollback["error"] = restore_error.what();
				logger().critical("Step {}: rollback of the failed attempt failed: {}", step, restore_error.what());
			}
			logger().flush();
			if (run_manifest_)
				run_manifest_->amend_last_step({{"rollback", rollback}});
			throw;
		}
	}

	json NonlinearElasticVarForm::attempt_state_fingerprint(const Eigen::VectorXd &sol) const
	{
		json fingerprint = {{"solution_size", sol.size()}, {"solution_norm", sol.norm()}, {"solution_linf", sol.size() > 0 ? sol.lpNorm<Eigen::Infinity>() : 0.0}};
		if (auto barrier = std::dynamic_pointer_cast<BarrierContactForm>(solve_data_.contact_form))
			fingerprint["contact"] = barrier->diagnostic_state();
		else if (solve_data_.contact_form)
			fingerprint["contact"] = {{"stiffness", solve_data_.contact_form->barrier_stiffness()}};
		if (solve_data_.friction_form)
		{
			const auto &lag = solve_data_.friction_form->friction_collision_set();
			double normal_force_sum = 0;
			for (size_t i = 0; i < lag.size(); ++i)
				normal_force_sum += lag[i].weight * lag[i].normal_force_magnitude;
			fingerprint["friction"] = {{"lag_size", lag.size()}, {"lagged_normal_force_sum", normal_force_sum}, {"trim_scale", solve_data_.friction_form->trim_scale()}};
		}
		json al = json::array();
		for (const auto &form : solve_data_.al_form)
			al.push_back({{"name", form->name()}, {"weight", form->lagrangian_weight()}, {"multiplier_norm", form->lagrange_multipliers().norm()}, {"multiplier_size", form->lagrange_multipliers().size()}});
		fingerprint["augmented_lagrangian"] = al;
		json weights = json::object();
		for (const auto &form : forms)
			weights[form->name()] = {{"weight", form->weight()}, {"enabled", form->enabled()}};
		fingerprint["forms"] = weights;
		if (solve_data_.time_integrator)
		{
			const auto &integrator = *solve_data_.time_integrator;
			fingerprint["history"] = {{"steps", integrator.steps()}, {"x_prev_norm", integrator.x_prev().norm()}, {"v_prev_norm", integrator.v_prev().norm()}, {"a_prev_norm", integrator.a_prev().norm()}, {"dt", integrator.dt()}};
			fingerprint["output_time_phase"] = output_time_phase_ == OutputTimePhase::CurrentStepBeforeAdvance ? "current_step_before_advance" : "history_head"; // RBR-01
		}
		return fingerprint;
	}

	void NonlinearElasticVarForm::save_diagnostic_form_state(const std::string &state_path) const
	{
		// Each step's AL stage starts from the multipliers the previous step
		// left (they are never reset between steps), so they are history: a
		// resumed run that starts them at zero begins its first step from a
		// different objective.
		io::write_matrix(state_path, "al_scalars", Eigen::MatrixXd(Eigen::MatrixXd::Constant(1, 1, double(solve_data_.al_form.size()))), /*replace=*/false);
		for (size_t i = 0; i < solve_data_.al_form.size(); ++i)
		{
			const Eigen::VectorXd &mults = solve_data_.al_form[i]->lagrange_multipliers();
			if (mults.size() > 0)
				io::write_matrix(state_path, fmt::format("al_multipliers_{}", i), Eigen::MatrixXd(mults), /*replace=*/false);
		}
		if (solve_data_.contact_form)
			solve_data_.contact_form->write_diagnostic_state(state_path);
		if (solve_data_.friction_form)
			solve_data_.friction_form->write_diagnostic_state(state_path);
	}

	void NonlinearElasticVarForm::serialize_checkpoint(
		io::CheckpointWriter &writer, const Eigen::MatrixXd &solution,
		const io::CheckpointMetadata &metadata) const
	{
		ElasticVarForm::serialize_checkpoint(writer, solution, metadata);
		if (has_macro_strain())
		{
			const std::string group = "/checkpoint/state/fork/macro_strain";
			if (displacement_gradient_.rows() != mesh_->dimension() || displacement_gradient_.cols() != mesh_->dimension() || !displacement_gradient_.allFinite() || !solve_data_.strain_al_lagr_form)
				log_and_throw_error("Cannot checkpoint uninitialized macro-strain history.");
			writer.write_matrix(group + "/gradient", displacement_gradient_);
			writer.write_attribute(group, "layout_version", long(1));
			writer.write_matrix(group + "/multipliers", solve_data_.strain_al_lagr_form->lagrange_multipliers());
			if (solve_data_.periodic_contact_form)
				solve_data_.periodic_contact_form->serialize_checkpoint(writer, group + "/periodic_contact");
		}

		const std::string al = "/checkpoint/state/fork/al";
		writer.write_long(al + "/count", long(solve_data_.al_form.size()));
		writer.write_attribute(al, "layout_version", long(1));
		for (size_t i = 0; i < solve_data_.al_form.size(); ++i)
		{
			const Eigen::VectorXd &multipliers = solve_data_.al_form[i]->lagrange_multipliers();
			if (multipliers.size() > 0)
				writer.write_matrix(al + "/multipliers_" + std::to_string(i), Eigen::MatrixXd(multipliers));
		}
		if (solve_data_.contact_form)
			solve_data_.contact_form->serialize_checkpoint(writer, "/checkpoint/state/fork/contact");
		if (solve_data_.friction_form)
			solve_data_.friction_form->serialize_checkpoint(writer, "/checkpoint/state/fork/friction");
	}

	void NonlinearElasticVarForm::restore_checkpoint_form_state(const Eigen::MatrixXd &sol)
	{
		if (!checkpoint_reader_)
			return;
		const auto &reader = checkpoint_reader_->get();
		const std::string path = reader.path().string();
		// Called only after init_solve constructs forms, initializes the
		// nonlinear problem and rebuilds the collision/friction sets at sol.
		// Upstream DOF reordering does not remap collision identities or AL
		// form indices. Refuse this combination rather than misapply history.
		if (checkpoint_reorder_enabled() && (reader.exists("/checkpoint/state/fork/contact") || reader.exists("/checkpoint/state/fork/friction")))
			log_and_throw_error("Checkpoint {}: input.checkpoint.reorder is not supported with fork contact/friction history; resume without reordering.", path);

		if ((!solve_data_.contact_form && reader.exists("/checkpoint/state/fork/contact"))
			|| (!solve_data_.friction_form && reader.exists("/checkpoint/state/fork/friction")))
			log_and_throw_error("Checkpoint {}: saved fork owner has no corresponding runtime contact/friction form", path);
		const std::string al = "/checkpoint/state/fork/al";
		if (!io::has_fork_checkpoint_group(reader, al))
			logger().warn("Checkpoint {} has no augmented-Lagrangian multipliers; they start at zero, so the run will not continue the saved one exactly.", path);
		else
		{
			const auto counts = reader.read_long_vector(al + "/count");
			if (counts.size() != 1)
				log_and_throw_error("Checkpoint {}: AL count must have exactly one entry", path);
			const long count = counts[0];
			if (count < 0 || size_t(count) != solve_data_.al_form.size())
				log_and_throw_error("Checkpoint {}: {} augmented-Lagrangian forms saved, this run has {}", path, count, solve_data_.al_form.size());
			std::vector<Eigen::MatrixXd> saved_multipliers(solve_data_.al_form.size());
			for (size_t i = 0; i < solve_data_.al_form.size(); ++i)
			{
				auto &form = *solve_data_.al_form[i];
				const std::string key = al + "/multipliers_" + std::to_string(i);
				if (form.lagrange_multipliers().size() == 0)
				{
					if (reader.exists(key))
						log_and_throw_error("Checkpoint {}: unexpected multipliers for empty AL form {}", path, i);
					continue;
				}
				if (!reader.exists(key))
					log_and_throw_error("Checkpoint {}: missing {}", path, key);
				const Eigen::MatrixXd multipliers = reader.read_matrix(key);
				if (multipliers.cols() != 1 || multipliers.rows() != form.lagrange_multipliers().size())
					log_and_throw_error("Checkpoint {}: {} has {} entries, expected {}", path, key, multipliers.size(), form.lagrange_multipliers().size());
				io::validate_checkpoint_multipliers(multipliers, checkpoint_reorder_enabled(), path + ":" + key);
				saved_multipliers[i] = multipliers;
			}
			// Validate every owner entry before mutating any live multiplier.
			for (size_t i = 0; i < saved_multipliers.size(); ++i)
			{
				const auto &multipliers = saved_multipliers[i];
				if (multipliers.size() != 0)
					solve_data_.al_form[i]->set_lagrange_multipliers(Eigen::Map<const Eigen::VectorXd>(multipliers.data(), multipliers.size()));
			}
		}
		if (!solve_data_.contact_form)
			return;
		if (!solve_data_.contact_form->deserialize_checkpoint(reader, "/checkpoint/state/fork/contact", sol.col(0)))
		{
			logger().warn("Checkpoint {} has no contact stiffness state; the contact controller starts fresh, so the run will not continue the saved one exactly.", path);
			return;
		}
		// Contact state must precede the saved friction lag forces.
		if (solve_data_.friction_form && !solve_data_.friction_form->deserialize_checkpoint(reader, "/checkpoint/state/fork/friction", sol.col(0)))
			logger().warn("Checkpoint {}: friction lag not restored; the resumed friction may differ from the saved run.", path);
	}
} // namespace polyfem::varform
