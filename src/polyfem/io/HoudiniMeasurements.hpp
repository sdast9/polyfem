#pragma once

#include <polyfem/Common.hpp>

#include <filesystem>
#include <memory>
#include <string>

namespace polyfem::io
{
	class CheckpointReader;
	class CheckpointWriter;
	class RunManifest;

	/// Optional CLI postprocessing metadata, independent of the physics state.
	/// Bind the original measurement sets before solving; never infer them from
	/// matching geometry, params, or files left over in the output directory.
	class HoudiniMeasurements
	{
	public:
		static std::shared_ptr<HoudiniMeasurements> from_input(const json &args, const std::filesystem::path &source);
		static std::shared_ptr<HoudiniMeasurements> from_checkpoint(const CheckpointReader &checkpoint);
		void embed(CheckpointWriter &writer) const;

		/// Called by the ordered writer only for newly written Volume frames.
		void record_frame(int index, const std::string &collection, const std::string &vtm, const std::string &extension);
		/// Called on the main thread, after the output queue drains.
		void publish(RunManifest &manifest) const;

	private:
		static std::shared_ptr<HoudiniMeasurements> verified(std::string bytes, const std::string &digest);
		std::string scene_, digest_;
		json checkpoint_ = nullptr;
		std::filesystem::path collection_;
		json frames_ = json::object();
		bool failed_ = false;
	};
} // namespace polyfem::io
