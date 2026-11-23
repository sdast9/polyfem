#include "MatParams.hpp"
#include <polyfem/utils/MaterialFileCache.hpp>

#include <polyfem/utils/JSONUtils.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polyfem/utils/StringUtils.hpp> // utils::resolve_path
#include <algorithm>
#include <filesystem>
#include <functional>
#include <iostream>
#include <sstream>
#include <map>
#include <memory>

namespace polyfem::assembler
{
	namespace
	{
		void commit_material_value(utils::ExpressionValue &value, utils::ExpressionValue next,
								   std::size_t &nonconstant_count, std::size_t &time_dependent_count)
		{
			const bool was_nonconstant = !value.is_constant();
			const bool was_time_dependent = value.is_time_dependent();
			value = std::move(next);
			nonconstant_count -= was_nonconstant;
			nonconstant_count += !value.is_constant();
			time_dependent_count -= was_time_dependent;
			time_dependent_count += value.is_time_dependent();
		}

		double convert_to_lambda(const bool is_volume, const double E, const double nu)
		{
			if (is_volume)
				return (E * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));

			return (nu * E) / (1.0 - nu * nu);
		}

		// Reads a named VECTORS array under CELL_DATA from a legacy ASCII VTK
		// file. Returns one Eigen::Vector3d per cell, in file order.
		std::vector<Eigen::Vector3d> read_cell_vectors_legacy_vtk(
			std::istream &in,
			const std::string &description,
			const std::string &field_name)
		{
			std::vector<Eigen::Vector3d> out;
			std::string line;
			int n_cell_data = -1;
			bool found = false;

			while (std::getline(in, line))
			{
				std::istringstream ss(line);
				std::string tok;
				ss >> tok;
				if (tok == "CELL_DATA")
				{
					ss >> n_cell_data;
				}
				else if (tok == "VECTORS")
				{
					std::string name;
					ss >> name;
					if (name != field_name)
						continue;
					if (n_cell_data < 0)
						log_and_throw_error("VECTORS encountered before CELL_DATA in fiber VTK");
					out.resize(n_cell_data);
					for (int i = 0; i < n_cell_data; ++i)
					{
						if (!(in >> out[i].x() >> out[i].y() >> out[i].z()))
						{
							if (in.eof())
								log_and_throw_error(fmt::format(
									"Fiber VTK '{}' ended early: expected {} vectors, found {}", description, n_cell_data, i));
							// RB-11: a nan/inf or non-numeric token fails the extraction
							log_and_throw_error(fmt::format(
								"Fiber VTK '{}': vector {} of '{}' is not three finite numbers", description, i, field_name));
						}
						if (!out[i].allFinite())
							log_and_throw_error(fmt::format(
								"Fiber VTK '{}': vector {} of '{}' is not finite ({}, {}, {})", description, i, field_name, out[i].x(), out[i].y(), out[i].z()));
					}
					found = true;
					break;
				}
			}
			if (!found)
				log_and_throw_error(fmt::format(
					"VECTORS '{}' not found under CELL_DATA in {}", field_name, description));
			return out;
		}

		double convert_to_mu(const double E, const double nu)
		{
			return E / (2.0 * (1.0 + nu));
		}
	} // namespace

	void copy_material_element_binding(const json &from, json &to)
	{
		if (from.contains(MATERIAL_ELEMENT_INDEX))
			to[MATERIAL_ELEMENT_INDEX] = from[MATERIAL_ELEMENT_INDEX];
		if (from.contains(MATERIAL_ELEMENT_COUNTS))
			to[MATERIAL_ELEMENT_COUNTS] = from[MATERIAL_ELEMENT_COUNTS];
	}

	void bind_material_value(utils::ExpressionValue &value, const json &params, const std::string &what)
	{
		const int local = params.contains(MATERIAL_ELEMENT_INDEX) ? params[MATERIAL_ELEMENT_INDEX].get<int>() : -1;
		if (params.contains(MATERIAL_ELEMENT_COUNTS))
		{
			const auto &counts = params[MATERIAL_ELEMENT_COUNTS];
			value.bind_per_element(local, counts[0].get<Eigen::Index>(), counts[1].get<Eigen::Index>(), what);
		}
		else if (local >= 0)
		{
			value.set_index(local);
		}
	}

	bool materials_use_per_element_files(const json &materials, const std::string &root_path, std::string &where)
	{
		std::function<bool(const json &, const std::string &)> scan = [&](const json &mat, const std::string &prefix) {
			if (mat.is_array())
			{
				for (size_t i = 0; i < mat.size(); ++i)
					if (scan(mat[i], prefix + "[" + std::to_string(i) + "]"))
						return true;
				return false;
			}
			if (!mat.is_object())
				return false;
			for (const auto &[key, value] : mat.items())
			{
				const std::string path = prefix.empty() ? key : prefix + "/" + key;
				if (key == "models" && value.is_array())
				{
					if (scan(value, path))
						return true;
					continue;
				}
				if (key == "fiber_direction" && value.is_object() && value.value("type", std::string()) == "per_element_file")
				{
					where = path;
					return true;
				}
				if (value.is_string() && key != "type" && key != "id")
				{
					std::error_code ec;
					if (std::filesystem::is_regular_file(utils::resolve_path(value.get<std::string>(), root_path), ec))
					{
						where = path;
						return true;
					}
				}
			}
			return false;
		};
		return scan(materials, "materials");
	}

	GenericMatParam::GenericMatParam(const std::string &param_name)
		: param_name_(param_name)
	{
	}

	bool GenericMatParam::is_constant() const
	{
		return !param_.empty() && nonconstant_count_ == 0;
	}

	bool GenericMatParam::is_time_dependent() const
	{
		return param_.empty() || time_dependent_count_ != 0;
	}

	void GenericMatParam::ensure_value_slot(const int index, const std::string &unit_type)
	{
		for (int i = param_.size(); i <= index; ++i)
		{
			param_.emplace_back();
			param_.back().set_unit_type(unit_type);
		}
	}

	void GenericMatParam::add_multimaterial(const int index, const json &params, const std::string &unit_type, const io::ResourceIO &resources)
	{
		const auto input = params.find(param_name_);
		if (input == params.end())
		{
			ensure_value_slot(index, unit_type);
			return;
		}

		utils::ExpressionValue next;
		if (index < param_.size())
			next = param_[index];
		else
			next.set_unit_type(unit_type);
		next.init(*input, resources);
		bind_material_value(next, params, param_name_);
		ensure_value_slot(index, unit_type);
		commit_material_value(param_[index], std::move(next), nonconstant_count_, time_dependent_count_);
	}

	double GenericMatParam::operator()(const RowVectorNd &p, double t, int index) const
	{
		const double x = p(0);
		const double y = p(1);
		const double z = p.size() == 3 ? p(2) : 0;

		return (*this)(x, y, z, t, index);
	}

	double GenericMatParam::operator()(double x, double y, double z, double t, int index) const
	{
		assert(param_.size() == 1 || index < param_.size());

		const auto &tmp_param = param_.size() == 1 ? param_[0] : param_[index];

		return tmp_param(x, y, z, t, index);
	}

	GenericMatParams::GenericMatParams(const std::string &param_name)
		: param_name_(param_name)
	{
	}

	void GenericMatParams::add_multimaterial(const int index, const json &params, const std::string &unit_type, const io::ResourceIO &resources)
	{
		if (!params.contains(param_name_))
			return;

		std::vector<json> params_array = utils::json_as_array(params[param_name_]);
		// RB-11: every body must give the same number of terms; the assert was
		// dead in release builds and a shorter list read past its end.
		if (!params_.empty() && params_array.size() != params_.size())
			log_and_throw_error(
				"Material parameter '{}' has {} term(s) on element {} but {} on the elements before it; PolyFEM keeps one term list per law, so every body using this law must give the same number of terms (an implementation limitation, not a material restriction)",
				param_name_, params_array.size(), index, params_.size());

		std::vector<utils::ExpressionValue> next(params_array.size());
		for (int i = 0; i < params_array.size(); ++i)
		{
			if (!params_.empty() && index < params_[i].param_.size())
				next[i] = params_[i].param_[index];
			else
				next[i].set_unit_type(unit_type);
			next[i].init(params_array[i], resources);
			bind_material_value(next[i], params, param_name_ + "_" + std::to_string(i));
		}
		if (params_.empty())
			for (int i = 0; i < params_array.size(); ++i)
				params_.emplace_back(param_name_ + "_" + std::to_string(i));
		for (int i = 0; i < params_.size(); ++i)
		{
			auto &entry = params_[i];
			entry.ensure_value_slot(index, unit_type);
			commit_material_value(entry.param_[index], std::move(next[i]), entry.nonconstant_count_, entry.time_dependent_count_);
		}
	}

	void ElasticityTensor::resize(const int size)
	{
		if (size == 2)
			stiffness_tensor_.resize(3, 3);
		else
			stiffness_tensor_.resize(6, 6);

		stiffness_tensor_.setZero();

		size_ = size;
	}

	double ElasticityTensor::operator()(int i, int j) const
	{
		if (j < i)
		{
			std::swap(i, j);
		}

		assert(j >= i);
		return stiffness_tensor_(i, j);
	}

	double &ElasticityTensor::operator()(int i, int j)
	{
		if (j < i)
		{
			std::swap(i, j);
		}

		assert(j >= i);
		return stiffness_tensor_(i, j);
	}

	void ElasticityTensor::set_from_entries(const std::vector<double> &entries, const std::string &stress_units, const io::ResourceIO &resources)
	{
		if (size_ == 2)
		{
			if (entries.size() == 4)
			{
				set_orthotropic(
					entries[0],
					entries[1],
					entries[2],
					entries[3], stress_units, resources);

				return;
			}

			assert(entries.size() >= 6);

			(*this)(0, 0) = entries[0];
			(*this)(0, 1) = entries[1];
			(*this)(0, 2) = entries[2];

			(*this)(1, 1) = entries[3];
			(*this)(1, 2) = entries[4];

			(*this)(2, 2) = entries[5];
		}
		else
		{
			if (entries.size() == 5)
			{
				set_transversely_isotropic(
					entries[0],
					entries[1],
					entries[2],
					entries[3],
					entries[4],
					stress_units, resources);

				return;
			}
			else if (entries.size() == 9)
			{
				set_orthotropic(
					entries[0],
					entries[1],
					entries[2],
					entries[3],
					entries[4],
					entries[5],
					entries[6],
					entries[7],
					entries[8], stress_units, resources);

				return;
			}
			assert(entries.size() >= 21);

			(*this)(0, 0) = entries[0];
			(*this)(0, 1) = entries[1];
			(*this)(0, 2) = entries[2];
			(*this)(0, 3) = entries[3];
			(*this)(0, 4) = entries[4];
			(*this)(0, 5) = entries[5];

			(*this)(1, 1) = entries[6];
			(*this)(1, 2) = entries[7];
			(*this)(1, 3) = entries[8];
			(*this)(1, 4) = entries[9];
			(*this)(1, 5) = entries[10];

			(*this)(2, 2) = entries[11];
			(*this)(2, 3) = entries[12];
			(*this)(2, 4) = entries[13];
			(*this)(2, 5) = entries[14];

			(*this)(3, 3) = entries[15];
			(*this)(3, 4) = entries[16];
			(*this)(3, 5) = entries[17];

			(*this)(4, 4) = entries[18];
			(*this)(4, 5) = entries[19];

			(*this)(5, 5) = entries[20];
		}
	}

	void ElasticityTensor::set_from_lambda_mu(const double lambda, const double mu, const std::string &stress_units, const io::ResourceIO &resources)
	{
		if (size_ == 2)
		{
			(*this)(0, 0) = 2 * mu + lambda;
			(*this)(0, 1) = lambda;
			(*this)(0, 2) = 0;

			(*this)(1, 1) = 2 * mu + lambda;
			(*this)(1, 2) = 0;

			(*this)(2, 2) = mu;
		}
		else
		{
			(*this)(0, 0) = 2 * mu + lambda;
			(*this)(0, 1) = lambda;
			(*this)(0, 2) = lambda;
			(*this)(0, 3) = 0;
			(*this)(0, 4) = 0;
			(*this)(0, 5) = 0;

			(*this)(1, 1) = 2 * mu + lambda;
			(*this)(1, 2) = lambda;
			(*this)(1, 3) = 0;
			(*this)(1, 4) = 0;
			(*this)(1, 5) = 0;

			(*this)(2, 2) = 2 * mu + lambda;
			(*this)(2, 3) = 0;
			(*this)(2, 4) = 0;
			(*this)(2, 5) = 0;

			(*this)(3, 3) = mu;
			(*this)(3, 4) = 0;
			(*this)(3, 5) = 0;

			(*this)(4, 4) = mu;
			(*this)(4, 5) = 0;

			(*this)(5, 5) = mu;
		}
	}

	void ElasticityTensor::set_from_young_poisson(const double young, const double nu, const std::string &stress_units, const io::ResourceIO &resources)
	{
		if (size_ == 2)
		{
			stiffness_tensor_ << 1.0, nu, 0.0,
				nu, 1.0, 0.0,
				0.0, 0.0, (1.0 - nu) / 2.0;
			stiffness_tensor_ *= young / (1.0 - nu * nu);
		}
		else
		{
			assert(size_ == 3);
			const double v = nu;
			stiffness_tensor_ << 1. - v, v, v, 0, 0, 0,
				v, 1. - v, v, 0, 0, 0,
				v, v, 1. - v, 0, 0, 0,
				0, 0, 0, (1. - 2. * v) / 2., 0, 0,
				0, 0, 0, 0, (1. - 2. * v) / 2., 0,
				0, 0, 0, 0, 0, (1. - 2. * v) / 2.;
			stiffness_tensor_ *= young / ((1. + v) * (1. - 2. * v));
		}
	}

	void ElasticityTensor::set_orthotropic(
		double Ex, double Ey, double Ez,
		double nuXY, double nuXZ, double nuYZ,
		double muYZ, double muZX, double muXY, const std::string &stress_units, const io::ResourceIO &resources)
	{
		assert(size_ == 3);

		// Engineering-strain Voigt compliance [xx, yy, zz, 2*yz, 2*zx, 2*xy]
		// (matches HookeLinearElasticity / SaintVenantElasticity and
		// set_transversely_isotropic; eFunda lists tensorial shear compliance
		// 1/(2*G) for unscaled eps_ij, whereas gamma_ij = 2*eps_ij uses 1/G).
		double nuYX = nuXY * Ey / Ex;
		double nuZX = nuXZ * Ez / Ex;
		double nuZY = nuYZ * Ez / Ey;

		Eigen::MatrixXd compliance;
		compliance.setZero(6, 6);
		compliance << 1 / Ex, -nuYX / Ey, -nuZX / Ez, 0, 0, 0,
			-nuXY / Ex, 1 / Ey, -nuZY / Ez, 0, 0, 0,
			-nuXZ / Ex, -nuYZ / Ey, 1 / Ez, 0, 0, 0,
			0, 0, 0, 1 / muYZ, 0, 0,
			0, 0, 0, 0, 1 / muZX, 0,
			0, 0, 0, 0, 0, 1 / muXY;
		stiffness_tensor_ = compliance.inverse();
	}

	void ElasticityTensor::set_orthotropic(double Ex, double Ey, double nuXY, double muXY, const std::string &stress_units, const io::ResourceIO &resources)
	{
		assert(size_ == 2);

		// Engineering-strain Voigt compliance [xx, yy, 2*xy].
		double nuYX = nuXY * Ey / Ex;

		Eigen::MatrixXd compliance;
		compliance.setZero(3, 3);
		compliance << 1.0 / Ex, -nuYX / Ey, 0.0,
			-nuXY / Ex, 1.0 / Ey, 0.0,
			0.0, 0.0, 1.0 / muXY;
		stiffness_tensor_ = compliance.inverse();
	}

	void ElasticityTensor::set_transversely_isotropic(
		double Et, double Ea,
		double nu_t, double nu_a,
		double Ga, const std::string &stress_units, const io::ResourceIO &resources)
	{
		assert(size_ == 3);

		// from https://osupdocs.forestry.oregonstate.edu/index.php/Transversely_Isotropic_Material
		Eigen::MatrixXd compliance;
		compliance.setZero(6, 6);
		compliance << 1 / Et, -nu_t / Et, -nu_a / Ea, 0, 0, 0,
			-nu_t / Et, 1 / Et, -nu_a / Ea, 0, 0, 0,
			-nu_a / Ea, -nu_a / Ea, 1 / Ea, 0, 0, 0,
			0, 0, 0, 1 / Ga, 0, 0,
			0, 0, 0, 0, 1 / Ga, 0,
			0, 0, 0, 0, 0, (2 * (1 + nu_t)) / Et;
		stiffness_tensor_ = compliance.inverse();
	}

	template <int DIM>
	double ElasticityTensor::compute_stress(const std::array<double, DIM> &strain, const int j) const
	{
		double res = 0;

		for (int k = 0; k < DIM; ++k)
			res += (*this)(j, k) * strain[k];

		return res;
	}

	void ElasticityTensor::rotate_stiffness(const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 6, 6> &rotation_mtx_voigt)
	{
		// operator()(i, j) writes only the upper triangle (used by
		// set_from_entries and set_from_lambda_mu), so mirror it before
		// forming the full matrix product M * C * M^T.
		const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 0, 6, 6> sym =
			stiffness_tensor_.template selfadjointView<Eigen::Upper>();
		reference_stiffness_tensor_ = sym;
		stiffness_tensor_ = rotation_mtx_voigt * sym * rotation_mtx_voigt.transpose();
	}

	void ElasticityTensor::unrotate_stiffness()
	{
		stiffness_tensor_ = reference_stiffness_tensor_;
	}

	LameParameters::LameParameters()
	{
		lambda_or_E_.emplace_back();
		lambda_or_E_.back().init(1.0);

		mu_or_nu_.emplace_back();
		mu_or_nu_.back().init(1.0);
		size_ = -1;
		is_lambda_mu_ = true;
	}

	bool LameParameters::is_time_dependent() const
	{
		const auto depends_on_time = [](const utils::ExpressionValue &value) { return value.is_time_dependent(); };
		return std::any_of(lambda_or_E_.begin(), lambda_or_E_.end(), depends_on_time)
			   || std::any_of(mu_or_nu_.begin(), mu_or_nu_.end(), depends_on_time);
	}

	void LameParameters::lambda_mu(double px, double py, double pz, double x, double y, double z, double t, int el_id, double &lambda, double &mu) const
	{
		assert(lambda_or_E_.size() == 1 || el_id < lambda_or_E_.size());
		assert(mu_or_nu_.size() == 1 || el_id < mu_or_nu_.size());
		assert(size_ == 2 || size_ == 3);

		const auto &tmp1 = lambda_or_E_.size() == 1 ? lambda_or_E_[0] : lambda_or_E_[el_id];
		const auto &tmp2 = mu_or_nu_.size() == 1 ? mu_or_nu_[0] : mu_or_nu_[el_id];

		double llambda = tmp1(x, y, z, t, el_id);
		double mmu = tmp2(x, y, z, t, el_id);

		if (!is_lambda_mu_)
		{
			lambda = convert_to_lambda(size_ == 3, llambda, mmu);
			mu = convert_to_mu(llambda, mmu);
		}
		else
		{
			lambda = llambda;
			mu = mmu;
		}

		if (lambda_mat_.size() > el_id && mu_mat_.size() > el_id)
		{
			lambda = lambda_mat_(el_id);
			mu = mu_mat_(el_id);
		}

		// No finiteness asserts here: validate_material_parameters (RB-11)
		// evaluates these values at the element barycentres to report a
		// non-finite pair as a named error, and the shear-only laws take
		// nu = 1/2 (an infinite lambda they never use) by design.
	}

	void LameParameters::add_multimaterial(const int index, const json &params, const bool is_volume, const std::string &stress_unit, const io::ResourceIO &resources)
	{
		const int size = is_volume ? 3 : 2;
		assert(size_ == -1 || size == size_);
		size_ = size;

		for (int i = lambda_or_E_.size(); i <= index; ++i)
		{
			lambda_or_E_.emplace_back();
			lambda_or_E_.back().set_unit_type(stress_unit);
			mu_or_nu_.emplace_back();
			mu_or_nu_.back().set_unit_type("");
		}

		if (params.count("young"))
		{
			set_e_nu(index, params["young"], params["nu"], stress_unit, resources);
		}
		else if (params.count("E"))
		{
			set_e_nu(index, params["E"], params["nu"], stress_unit, resources);
		}
		else if (params.count("lambda"))
		{
			lambda_or_E_[index].init(params["lambda"], resources);
			mu_or_nu_[index].init(params["mu"], resources);

			lambda_or_E_[index].set_unit_type(stress_unit);
			mu_or_nu_[index].set_unit_type(stress_unit);
			is_lambda_mu_ = true;
		}

		bind_material_value(lambda_or_E_[index], params, is_lambda_mu_ ? "lambda" : "E");
		bind_material_value(mu_or_nu_[index], params, is_lambda_mu_ ? "mu" : "nu");
	}

	void LameParameters::set_e_nu(const int index, const json &E, const json &nu, const std::string &stress_unit, const io::ResourceIO &resources)
	{
		// TODO: conversion is always called
		is_lambda_mu_ = false;
		lambda_or_E_[index].init(E, resources);
		mu_or_nu_[index].init(nu, resources);

		lambda_or_E_[index].set_unit_type(stress_unit);
		// nu has no unit
		mu_or_nu_[index].set_unit_type("");
	}

	Density::Density()
	{
		rho_.emplace_back();
		rho_.back().init(1.0);
	}

	bool Density::is_constant() const
	{
		return nonconstant_count_ == 0;
	}

	bool Density::is_time_dependent() const
	{
		return time_dependent_count_ != 0;
	}

	double Density::operator()(double px, double py, double pz, double x, double y, double z, double t, int el_id) const
	{
		assert(rho_.size() == 1 || el_id < rho_.size());

		const auto &tmp = rho_.size() == 1 ? rho_[0] : rho_[el_id];
		const double res = tmp(x, y, z, t, el_id);
		assert(!std::isnan(res));
		assert(!std::isinf(res));
		return res;
	}

	void Density::add_multimaterial(const int index, const json &params, const std::string &density_unit, const io::ResourceIO &resources)
	{
		utils::ExpressionValue next;
		if (index < rho_.size())
			next = rho_[index];
		if (params.count("rho"))
			next.init(params["rho"], resources);
		else if (params.count("density"))
			next.init(params["density"], resources);
		bind_material_value(next, params, "rho");
		next.set_unit_type(density_unit);
		if (index >= rho_.size())
			rho_.resize(index + 1);
		commit_material_value(rho_[index], std::move(next), nonconstant_count_, time_dependent_count_);
	}

	ThermalMassDensity::ThermalMassDensity()
		: rho_("rho"), heat_capacity_("heat_capacity")
	{
	}

	bool ThermalMassDensity::is_constant() const
	{
		return rho_.is_constant() && heat_capacity_.is_constant();
	}

	bool ThermalMassDensity::is_time_dependent() const
	{
		return rho_.is_time_dependent() || heat_capacity_.is_time_dependent();
	}

	void ThermalMassDensity::add_multimaterial(const int index, const json &params, const std::string &density_unit, const io::ResourceIO &resources)
	{
		add_multimaterial(index, params, density_unit, "", resources);
	}

	void ThermalMassDensity::add_multimaterial(const int index, const json &params, const std::string &density_unit, const std::string &heat_capacity_unit, const io::ResourceIO &resources)
	{
		rho_.add_multimaterial(index, params, density_unit, resources);
		heat_capacity_.add_multimaterial(index, params, heat_capacity_unit, resources);
	}

	double ThermalMassDensity::operator()(double px, double py, double pz, double x, double y, double z, double t, int el_id) const
	{
		const double rho = rho_(x, y, z, t, el_id);
		const double heat_capacity = heat_capacity_(x, y, z, t, el_id);
		const double res = rho * heat_capacity;
		assert(!std::isnan(res));
		assert(!std::isinf(res));
		return res;
	}

	double ThermalMassDensity::rho(const RowVectorNd &p, double t, int el_id) const
	{
		return rho_(p, t, el_id);
	}

	double ThermalMassDensity::heat_capacity(const RowVectorNd &p, double t, int el_id) const
	{
		return heat_capacity_(p, t, el_id);
	}

	FiberDirection::FiberDirection()
	{
	}

	void FiberDirection::resize(const int size)
	{
		assert(size == 2 || size == 3);
		size_ = size;
		if (!dir_.empty())
		{
			for (const auto &m : dir_)
			{
				assert((m.rows() == size && m.cols() == size) || (m.rows() == size && m.cols() == 1));
			}
		}
	}

	Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 3, 3> FiberDirection::operator()(double px, double py, double pz, double x, double y, double z, double t, int el_id) const
	{
		// Per-element fiber file: bound by global el_id, returned as a size_ x 1
		// column vector so downstream is_a_vector logic is unchanged.
		if (use_per_element_file_)
		{
			int row = el_id;
			if (!per_el_rows_global_)
			{
				if (el_id < 0 || el_id >= static_cast<int>(per_el_local_index_.size()) || per_el_local_index_[el_id] < 0)
					log_and_throw_error(fmt::format(
						"Fiber file rows are body-local but element {} has no body-local index", el_id));
				row = per_el_local_index_[el_id];
			}
			if (row < 0 || row >= static_cast<int>(per_el_fibers_->size()))
				log_and_throw_error(fmt::format(
					"Fiber el_id {} out of range [0,{})", row, per_el_fibers_->size()));
			Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 3, 3> res;
			res.resize(size_, 1);
			for (int i = 0; i < size_; ++i)
				res(i, 0) = (*per_el_fibers_)[row](i);
			return res;
		}

		assert(dir_.size() == 1 || el_id < dir_.size());

		const auto &tmp = dir_.size() == 1 ? dir_[0] : dir_[el_id];
		Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 3, 3> res;
		res.resize(tmp.rows(), tmp.cols());
		for (int i = 0; i < tmp.rows(); ++i)
		{
			for (int j = 0; j < tmp.cols(); ++j)
			{
				res(i, j) = tmp(i, j)(x, y, z, t, el_id);

				assert(!std::isnan(res(i, j)));
				assert(!std::isinf(res(i, j)));
			}
		}
		return res;
	}

	bool FiberDirection::has_uniform_rotation() const
	{
		if (per_element_rotation_)
			return false;
		if (!has_rotation_)
			return true;
		if (use_per_element_file_ || dir_.size() != 1)
			return false;

		const auto &rotation = dir_.front();
		return rotation.rows() == size_ && rotation.cols() == size_
			   && std::all_of(rotation.data(), rotation.data() + rotation.size(),
							  [](const utils::ExpressionValue &entry) { return entry.is_constant(); });
	}

	Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 6, 6> FiberDirection::stiffness_rotation_voigt(double px, double py, double pz, double x, double y, double z, double t, int el_id) const
	{
		// Exact Bond stress/stiffness transformation matrix M for engineering
		// Voigt notation (stress [xx, yy, zz, yz, xz, xy], strain [xx, yy, zz,
		// 2*yz, 2*xz, 2*xy]) so that C' = M * C * M^T matches 4th-order tensor
		// rotation C'_{ijkl} = R_{ip} R_{jq} R_{kr} R_{ls} C_{pqrs}.

		Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 3, 3> rot = (*this)(px, py, pz, x, y, z, t, el_id);
		Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, 1, 6, 6> res;

		int dim = rot.rows();

		if (dim == 2)
		{
			res.resize(3, 3);
			res << rot(0, 0) * rot(0, 0), rot(0, 1) * rot(0, 1), 2.0 * rot(0, 0) * rot(0, 1),
				rot(1, 0) * rot(1, 0), rot(1, 1) * rot(1, 1), 2.0 * rot(1, 0) * rot(1, 1),
				rot(0, 0) * rot(1, 0), rot(0, 1) * rot(1, 1), rot(0, 0) * rot(1, 1) + rot(0, 1) * rot(1, 0);
		}
		else
		{
			assert(dim == 3);
			res.resize(6, 6);
			res << rot(0, 0) * rot(0, 0), rot(0, 1) * rot(0, 1), rot(0, 2) * rot(0, 2), 2.0 * rot(0, 1) * rot(0, 2), 2.0 * rot(0, 0) * rot(0, 2), 2.0 * rot(0, 0) * rot(0, 1),
				rot(1, 0) * rot(1, 0), rot(1, 1) * rot(1, 1), rot(1, 2) * rot(1, 2), 2.0 * rot(1, 1) * rot(1, 2), 2.0 * rot(1, 0) * rot(1, 2), 2.0 * rot(1, 0) * rot(1, 1),
				rot(2, 0) * rot(2, 0), rot(2, 1) * rot(2, 1), rot(2, 2) * rot(2, 2), 2.0 * rot(2, 1) * rot(2, 2), 2.0 * rot(2, 0) * rot(2, 2), 2.0 * rot(2, 0) * rot(2, 1),
				rot(1, 0) * rot(2, 0), rot(1, 1) * rot(2, 1), rot(1, 2) * rot(2, 2), rot(1, 1) * rot(2, 2) + rot(1, 2) * rot(2, 1), rot(1, 0) * rot(2, 2) + rot(1, 2) * rot(2, 0), rot(1, 0) * rot(2, 1) + rot(1, 1) * rot(2, 0),
				rot(0, 0) * rot(2, 0), rot(0, 1) * rot(2, 1), rot(0, 2) * rot(2, 2), rot(0, 1) * rot(2, 2) + rot(0, 2) * rot(2, 1), rot(0, 0) * rot(2, 2) + rot(0, 2) * rot(2, 0), rot(0, 0) * rot(2, 1) + rot(0, 1) * rot(2, 0),
				rot(0, 0) * rot(1, 0), rot(0, 1) * rot(1, 1), rot(0, 2) * rot(1, 2), rot(0, 1) * rot(1, 2) + rot(0, 2) * rot(1, 1), rot(0, 0) * rot(1, 2) + rot(0, 2) * rot(1, 0), rot(0, 0) * rot(1, 1) + rot(0, 1) * rot(1, 0);
		}

		return res;
	}

	void FiberDirection::add_multimaterial(const int index, const json &dir, const std::string &unit, const io::ResourceIO &resources, const json &binding)
	{
		// Per-element fiber file:
		//   { "type": "per_element_file", "path": "...vtk", "field": "FIB_DIR1" }
		// Read once at setup, bound by global el_id, normalized at load.
		// NOTE: a JSON object with keys {type, path, field} reports size() == 3, so
		// this MUST precede the size-based checks below to avoid being misread as a
		// 3-component vector.
		if (dir.is_object() && dir.value("type", std::string()) == "per_element_file")
		{
			const std::string field = dir.value("field", std::string("FIB_DIR1"));
			const std::string path = dir.at("path").get<std::string>();
			const std::string p = resources.describe(path);
			const std::string key = p + "\n" + field;

			// add_multimaterial runs once per element, so loading here without a
			// cache re-reads and re-stores the whole file per element (O(n^2) in
			// time and memory). Load once per (path, field) per input snapshot.
			const auto snapshot = utils::MaterialFileCacheScope::current();
			// RB-11: rows are global element ids when the file has one row per
			// element of the mesh, body-local indices when it has one row per
			// element of the body the material is given for; any other length
			// does not describe this mesh. Without binding keys (callers other
			// than Assembler::set_materials) rows stay global.
			const auto bind_rows = [&]() {
				if (!binding.contains(MATERIAL_ELEMENT_COUNTS))
					return;
				const auto &counts = binding[MATERIAL_ELEMENT_COUNTS];
				const long n_body = counts[0].get<long>(), n_global = counts[1].get<long>();
				const long rows = long(per_el_fibers_->size());
				if (rows == n_global)
					per_el_rows_global_ = true;
				else if (rows == n_body)
				{
					per_el_rows_global_ = false;
					const int local = binding.value(MATERIAL_ELEMENT_INDEX, -1);
					if (local < 0)
						log_and_throw_error("Per-element fiber file '{}' has {} rows but no body-local element index is available", p, rows);
					if (per_el_local_index_.size() < size_t(n_global))
						per_el_local_index_.resize(n_global, -1);
					per_el_local_index_[index] = local;
				}
				else
					log_and_throw_error(
						"Per-element fiber file '{}' (field '{}') has {} vectors, but it needs one per element of the FE mesh ({}) or per element of the body it is given for ({}); the file does not describe this mesh",
						p, field, rows, n_global, n_body);
			};

			if (use_per_element_file_)
			{
				if (key != per_el_key_)
					log_and_throw_error(fmt::format(
						"Conflicting per-element fiber files for one material: '{}' and '{}'. "
						"All bodies sharing a material model must name the same file/field.",
						per_el_key_.substr(0, per_el_key_.find('\n')), p));
				if (per_el_snapshot_.lock() == snapshot)
				{
					bind_rows();
					return; // already loaded within this snapshot
				}
			}

			per_el_fibers_ = snapshot->fibers("resource:" + p, field, [&]() {
				auto input = resources.open(path, false);
				auto loaded = read_cell_vectors_legacy_vtk(*input, p, field);
				for (auto &v : loaded)
				{
					const double n = v.norm();
					if (n < 1e-12)
						log_and_throw_error("Zero-length fiber vector in per-element file");
					v /= n;
				}
				logger().info("FiberDirection: loaded {} per-element fibers ('{}') from {}", loaded.size(), field, p);
				return loaded;
			});

			per_el_key_ = key;
			per_el_snapshot_ = snapshot;
			use_per_element_file_ = true;
			has_rotation_ = false; // a direction vector, not a rotation matrix
			bind_rows();
			return; // dir_ left empty; operator() short-circuits
		}

		for (int i = dir_.size(); i <= index; ++i)
		{
			dir_.emplace_back();
		}

		if (dir.size() == 3 || dir.size() == 2)
		{
			const int size = dir.size();
			const int other_size = dir[0].is_array() ? size : 1;

			// RB-11: the dimension check was an assert (compiled out); a
			// constant zero vector went through unnormalised and silently
			// removed the fibre term. Expressions are checked at the element
			// barycentres by validate_material_parameters.
			if (size_ > 0 && size != size_)
				log_and_throw_error(fmt::format("Fiber direction has {} components but the problem is {}D: {}", size, size_, dir.dump()));
			if (other_size == 1)
			{
				bool all_numbers = true;
				double norm2 = 0;
				for (int i = 0; i < size; ++i)
				{
					if (!dir[i].is_number())
						all_numbers = false;
					else
						norm2 += dir[i].get<double>() * dir[i].get<double>();
				}
				if (all_numbers && !(norm2 > 1e-24))
					log_and_throw_error(fmt::format("Fiber direction {} is a zero vector; give a nonzero direction (HGODispersion normalises it, HGOFiber and ActiveFiber use its length as given)", dir.dump()));
				if (all_numbers && !std::isfinite(norm2))
					log_and_throw_error(fmt::format("Fiber direction {} is not finite", dir.dump()));
			}
			dir_[index].resize(size, other_size);
			for (int i = 0; i < size; ++i)
			{
				if (other_size == 1)
				{
					if (dir[i].is_array())
					{
						log_and_throw_error(fmt::format("Fiber must be a {} vector, row {} is {}", size, i, dir[i].dump()));
					}
					dir_[index](i, 0).init(dir[i], resources);
					dir_[index](i, 0).set_unit_type(unit);
					continue;
				}
				if (dir[i].size() != size)
				{
					log_and_throw_error(fmt::format("Fiber must be {}x{}, row {} is {}", size, other_size, i, dir[i].dump()));
				}
				for (int j = 0; j < size; ++j)
				{
					dir_[index](i, j).init(dir[i][j], resources);
					dir_[index](i, j).set_unit_type(unit);
				}
			}
			has_rotation_ = true;
		}
		else if (dir.size() == 9 || dir.size() == 4)
		{
			const int size = dir.size() == 9 ? 3 : 2;
			if (size_ > 0 && size != size_)
				log_and_throw_error(fmt::format("Fiber rotation matrix has {} entries ({}x{}) but the problem is {}D", dir.size(), size, size, size_));
			dir_[index].resize(size, size);
			for (int i = 0; i < size; ++i)
			{
				for (int j = 0; j < size; ++j)
				{
					dir_[index](i, j).init(dir[i * size + j], resources);
					dir_[index](i, j).set_unit_type(unit);
				}
			}
			has_rotation_ = true;
		}
		else if (dir.empty())
		{
			dir_[index].resize(size_, size_);
			for (int i = 0; i < size_; ++i)
			{
				for (int j = 0; j < size_; ++j)
				{
					dir_[index](i, j).init(i == j ? 1.0 : 0.0);
					dir_[index](i, j).set_unit_type(unit);
				}
			}
			has_rotation_ = false;
		}
		else
		{
			log_and_throw_error("Fiber direction must be a 3x3 or 2x2 matrix");
		}

		// A rotation assigned through a material array is element-specific even
		// when only the first element supplies an explicit matrix.
		if (has_rotation_ && binding.contains(MATERIAL_ELEMENT_INDEX))
			per_element_rotation_ = true;
	}

	// template instantiation
	template double ElasticityTensor::compute_stress<3>(const std::array<double, 3> &strain, const int j) const;
	template double ElasticityTensor::compute_stress<6>(const std::array<double, 6> &strain, const int j) const;

} // namespace polyfem::assembler
