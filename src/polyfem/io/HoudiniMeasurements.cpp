#include <polyfem/io/HoudiniMeasurements.hpp>
#include <polyfem/io/Checkpoint.hpp>
#include <polyfem/io/RunManifest.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polyfem/utils/Sha256.hpp>

#include <fstream>
#include <iterator>
#include <stdexcept>

namespace polyfem::io
{
	namespace fs = std::filesystem;

	namespace
	{
		constexpr auto scene_dataset = "/checkpoint/houdini/scene_record";
		constexpr auto digest_dataset = "/checkpoint/houdini/scene_sha256";

		json identify(const fs::path &path)
		{
			if (fs::is_symlink(path) || !fs::is_regular_file(path) || fs::file_size(path) == 0)
				throw std::runtime_error("Expected a regular output file: " + path.string());
			return {{"file", path.filename().string()}, {"sha256", utils::Sha256::of_file(path.string())}};
		}
	} // namespace

	std::shared_ptr<HoudiniMeasurements> HoudiniMeasurements::verified(std::string bytes, const std::string &digest)
	{
		if (bytes.empty() || utils::Sha256::of(bytes) != digest)
			throw std::runtime_error("The submitted Houdini measurement digest does not match.");
		const auto record = json::parse(bytes);
		if (record.at("schema") != "polyfem-houdini-scene" || record.at("version") != 1
			|| !record.at("force_sets").is_array() || !record.at("timeline").is_object())
			throw std::runtime_error("Unexpected Houdini measurement record.");
		auto result = std::make_shared<HoudiniMeasurements>();
		result->scene_ = std::move(bytes);
		result->digest_ = digest;
		return result;
	}

	std::shared_ptr<HoudiniMeasurements> HoudiniMeasurements::from_input(const json &args, const fs::path &source)
	{
		try
		{
			if (!args.contains("provenance") || !args["provenance"].is_object())
				return nullptr;
			const auto &producer = args["provenance"];
			const auto digest = producer.value("houdini_measurements_sha256", std::string());
			if (digest.empty() || producer.value("producer", std::string()) != "houdini")
				return nullptr;
			const auto path = source.parent_path() / "hda_measurements.json";
			if (source.empty() || fs::is_symlink(path) || !fs::is_regular_file(path))
				throw std::runtime_error("Expected hda_measurements.json beside the submitted input.");
			std::ifstream file(path, std::ios::binary);
			std::string bytes{std::istreambuf_iterator<char>(file), {}};
			return verified(std::move(bytes), digest);
		}
		catch (const std::exception &e)
		{
			logger().warn("Houdini measurements unavailable, continuing without named readback: {}", e.what());
			return nullptr;
		}
	}

	std::shared_ptr<HoudiniMeasurements> HoudiniMeasurements::from_checkpoint(const CheckpointReader &checkpoint)
	{
		try
		{
			if (!checkpoint.exists(scene_dataset))
				return nullptr;
			auto result = verified(checkpoint.read_string(scene_dataset), checkpoint.read_string(digest_dataset));
			const auto &meta = checkpoint.metadata();
			result->checkpoint_ = {{"time", meta.time}, {"output_index", meta.output_index}};
			return result;
		}
		catch (const std::exception &e)
		{
			logger().warn("Cannot recover Houdini measurements, continuing standalone restart: {}", e.what());
			return nullptr;
		}
	}

	void HoudiniMeasurements::embed(CheckpointWriter &writer) const
	{
		// Write into the same temporary file as the state before atomic publication.
		writer.write_string(scene_dataset, scene_);
		writer.write_string(digest_dataset, digest_);
	}

	void HoudiniMeasurements::record_frame(const int index, const std::string &collection, const std::string &vtm, const std::string &extension)
	{
		if (failed_ || collection.empty())
			return;
		try
		{
			const auto pvd = fs::absolute(collection).lexically_normal();
			const auto block = fs::absolute(vtm).lexically_normal();
			if (block.parent_path() != pvd.parent_path() || (!collection_.empty() && pvd != collection_))
				throw std::runtime_error("Place the PVD, VTM and volume data in the same output folder.");
			collection_ = pvd;
			const auto volume = fs::path(block).replace_extension(extension);
			frames_[std::to_string(index)] = {{"vtm", identify(block)}, {"volume", identify(volume)}};
		}
		catch (const std::exception &e)
		{
			failed_ = true;
			logger().warn("Houdini measurement output could not be verified: {}", e.what());
		}
	}

	void HoudiniMeasurements::publish(RunManifest &manifest) const
	{
		if (failed_ || frames_.empty())
			return;
		try
		{
			const auto directory = fs::absolute(manifest.path()).lexically_normal().parent_path();
			if (directory != collection_.parent_path())
				throw std::runtime_error("Place the run manifest beside the PVD.");
			const json receipt = {
				{"schema", "polyfem-houdini-readback"},
				{"version", 1},
				{"run_id", manifest.run_id()},
				{"checkpoint", checkpoint_},
				{"scene_record", scene_},
				{"scene_sha256", digest_},
				{"collection", identify(collection_)},
				{"frames", frames_},
			};
			const auto bytes = receipt.dump();
			const auto target = directory / "houdini-readback.json";
			const auto temporary = directory / ("houdini-readback." + utils::Sha256::of(manifest.run_id()).substr(0, 16) + ".tmp");
			std::ofstream file(temporary, std::ios::binary | std::ios::trunc);
			file << bytes;
			file.close();
			if (!file)
				throw std::runtime_error("Could not write " + temporary.string());
			fs::rename(temporary, target);
			manifest.record_houdini_readback(utils::Sha256::of(bytes));
		}
		catch (const std::exception &e)
		{
			logger().warn("Houdini measurement record unavailable: {}", e.what());
		}
	}
} // namespace polyfem::io
