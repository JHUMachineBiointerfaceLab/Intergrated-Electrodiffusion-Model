//
// Created by kopal on 7/20/2026.
//

#ifndef FIBERMODELING_CHECKPOINT_H
#define FIBERMODELING_CHECKPOINT_H

#include <cstdint>
#include <filesystem>
#include <vector>
#include <fstream>

#include <zpp_bits.h>

namespace Checkpoint
{
    namespace fs = std::filesystem;

    inline constexpr std::uint64_t magic = 0x53494D43484B5054ULL; // "SIMCHKPT"
    inline constexpr std::uint32_t abi_version = 1;

    struct Header {
        std::uint64_t magic_value = magic;
        std::uint32_t abi = abi_version;
        std::uint32_t reserved = 0;
        std::uint64_t payload_size = 0;
    };

    template <typename T>
    void save(T var, fs::path const& path)
    {
        std::vector<std::byte> payload;
        zpp::bits::out serializer{payload};
        auto result = serializer(var);

        if (zpp::bits::failure(result)) throw std::runtime_error("Could not serialize state for checkpoint!");

        Header header;
        header.payload_size = payload.size();

        spdlog::info("[Checkpoint] Writing checkpoint {} bytes to {}", payload.size(), path.string());

        std::ofstream out{path, std::ios::binary | std::ios::trunc};
        out.write(reinterpret_cast<char*>(&header), sizeof(header));
        out.write(reinterpret_cast<char*>(payload.data()), payload.size());
        out.flush();

        if (!out) throw std::runtime_error("Could not write to checkpoint to file");

        out.close();
    }

    template <typename T>
    T load(fs::path const& path)
    {
        std::ifstream in{path, std::ios::binary | std::ios::ate};
        if (!in) throw std::runtime_error{path.string()};

        unsigned long long filesize = in.tellg();
        spdlog::info("[Checkpoint] Loading {} bytes from {}", filesize, path.string());
        if (filesize < sizeof(Header)) throw std::runtime_error{path.string()};

        in.seekg(0, std::ios::beg);

        Header header{};
        in.read(reinterpret_cast<char*>(&header), sizeof(Header));
        if (!in) throw std::runtime_error("Could not read header from checkpoint file!");
        if (header.magic_value != magic) throw std::runtime_error("Invalid magic number in checkpoint file!");
        if (header.abi != abi_version) throw std::runtime_error("ABI version in checkpoint file doesn't match!");

        auto expected_size = sizeof(Header) + header.payload_size;
        if (expected_size != filesize) throw std::runtime_error("Checkpoint file size doesn't match!");

        std::vector<std::byte> payload(header.payload_size);
        in.read(reinterpret_cast<char*>(payload.data()), payload.size());
        if (!in) throw std::runtime_error("Could not read payload from checkpoint file!");

        T state{};
        zpp::bits::in deserializer{payload};

        auto result = deserializer(state);
        if (zpp::bits::failure(result)) throw std::runtime_error("Could not deserialize checkpoint!");

        return std::move(state);
    }
}

#endif //FIBERMODELING_CHECKPOINT_H
