#pragma once

#include "terrain.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

struct ObstacleMaterial
{
    Real mu{ Real(0.5) };
    Real energyThreshold{ 0 };
    Real restitution{ 0 };
};

struct ObstacleDefinition
{
    enum class Kind { Tree, Custom };
    Kind kind{ Kind::Tree };
    std::filesystem::path sourcePath, shapePath;
    std::size_t sourceRow{ 0 }; // One-based physical input line, including comments/header.
    MatX verticesK; // 3 x N, in the supplied local frame; never recentered.
    Vec3 origin{ Vec3::Zero() };
    Quat orientation{ Quat::Identity() };
    ObstacleMaterial material;
    Real height{ 0 }, diameterBase{ 0 }, diameterTop{ 0 };
};

struct ObstacleInputConfig
{
    std::vector<std::filesystem::path> treeLists, customLists;
    Real gridCellSize{ 10 };
    std::uint32_t treeSides{ 32 };
    bool contactLog{ false };
};

inline void validate_material(const ObstacleMaterial& material)
{
    if (!std::isfinite(material.mu) || material.mu < Real(0))
        throw std::runtime_error("obstacle mu must be finite and nonnegative");
    if (!std::isfinite(material.energyThreshold) || material.energyThreshold < Real(0))
        throw std::runtime_error("obstacle energy_threshold must be finite and nonnegative");
    if (!std::isfinite(material.restitution)
        || material.restitution < Real(0) || material.restitution > Real(1))
        throw std::runtime_error("obstacle restitution must be finite and in [0,1]");
}

namespace obstacle_io_detail {

[[noreturn]] inline void fail(const std::filesystem::path& path, std::size_t row,
    const std::string& message)
{
    throw std::runtime_error(path.string() + ":" + std::to_string(row) + ": " + message);
}

inline std::string trim(const std::string& text)
{
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

inline bool ignored(const std::string& line)
{
    const auto text = trim(line);
    return text.empty() || text.front() == '#';
}

inline Real number(const std::string& text, const std::filesystem::path& path,
    std::size_t row, const std::string& name)
{
    std::istringstream input(trim(text));
    input.imbue(std::locale::classic());
    Real value{};
    if (!(input >> value) || !std::isfinite(value))
        fail(path, row, "expected finite number for " + name);
    input >> std::ws;
    if (!input.eof()) fail(path, row, "invalid number for " + name);
    return value;
}

inline void check_material(const ObstacleMaterial& material,
    const std::filesystem::path& path, std::size_t row)
{
    try { validate_material(material); }
    catch (const std::runtime_error& error) { fail(path, row, error.what()); }
}

inline std::vector<std::string> whitespace_fields(const std::string& line)
{
    std::istringstream input(line);
    input.imbue(std::locale::classic());
    std::vector<std::string> fields;
    for (std::string field; input >> field;) fields.push_back(std::move(field));
    return fields;
}

inline std::vector<std::string> custom_fields(const std::string& line,
    const std::filesystem::path& path, std::size_t row)
{
    const std::string text = trim(line);
    if (text.empty()) return {};
    std::string shape;
    std::size_t end;
    if (text.front() == '"') {
        end = text.find('"', 1);
        if (end == std::string::npos) fail(path, row, "unterminated quoted shape path");
        shape = text.substr(1, end - 1);
        ++end;
        if (end < text.size() && !std::isspace(static_cast<unsigned char>(text[end])))
            fail(path, row, "expected whitespace after quoted shape path");
    } else {
        end = text.find_first_of(" \t\r\n");
        if (end == std::string::npos) end = text.size();
        shape = text.substr(0, end);
        if (shape.find('"') != std::string::npos) fail(path, row, "quote inside unquoted shape path");
    }
    // Quotes delimit only the path; backslashes remain literal for Windows paths.
    auto fields = whitespace_fields(text.substr(end));
    fields.insert(fields.begin(), std::move(shape));
    return fields;
}

inline Real terrain_height(const Terrain& terrain, Real x, Real y,
    const std::filesystem::path& path, std::size_t row)
{
    if (terrain.nx < 2 || terrain.ny < 2
        || terrain.z.cols() != terrain.nx || terrain.z.rows() != terrain.ny
        || !std::isfinite(terrain.cell) || terrain.cell <= Real(0)
        || !std::isfinite(terrain.invCell) || terrain.invCell <= Real(0)
        || !std::isfinite(terrain.xll) || !std::isfinite(terrain.yll)
        || !std::isfinite(terrain.xmax) || !std::isfinite(terrain.ymax))
        fail(path, row, "invalid DEM geometry");
    // Guard the shared sampler's integer conversion even for inconsistent DEM metadata.
    // Allow rounding at the last node; xmax/ymax remain the world-space boundary.
    const Real col = (x - terrain.xll) * terrain.invCell;
    const Real r = (y - terrain.yll) * terrain.invCell;
    if (!std::isfinite(col) || !std::isfinite(r)
        || col < Real(0) || r < Real(0)
        || col >= Real(terrain.nx) || r >= Real(terrain.ny))
        fail(path, row, "obstacle XY is outside DEM bounds");
    Real height{};
    std::uint32_t sampleRow{}, sampleCol{};
    if (!dem_height_at_xy(terrain, x, y, height, &sampleRow, &sampleCol))
        fail(path, row, "obstacle XY is outside DEM bounds");
    for (std::uint32_t dr = 0; dr < 2; ++dr)
        for (std::uint32_t dc = 0; dc < 2; ++dc)
            if (!std::isfinite(terrain.z(sampleRow + dr, sampleCol + dc)))
                fail(path, row, "obstacle XY touches DEM nodata");
    if (!std::isfinite(height)) fail(path, row, "nonfinite interpolated DEM height");
    return height;
}

inline MatX load_points(const std::filesystem::path& path)
{
    std::string extension = path.extension().string();
    for (auto& ch : extension) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (extension != ".pts") fail(path, 0, "custom shape must be a .pts file");
    std::ifstream input(path);
    if (!input) fail(path, 0, "cannot open custom shape");
    std::vector<Vec3> points;
    std::size_t row = 0;
    for (std::string line; std::getline(input, line);) {
        ++row;
        if (ignored(line)) continue;
        const auto fields = whitespace_fields(line);
        if (fields.size() != 3) fail(path, row, "expected exactly three XYZ columns");
        points.emplace_back(number(fields[0], path, row, "x"),
            number(fields[1], path, row, "y"), number(fields[2], path, row, "z"));
    }
    if (input.bad()) fail(path, row, "error reading custom shape");
    if (points.size() < 4) fail(path, row, "custom shape requires at least four XYZ points");
    MatX vertices(3, static_cast<Eigen::Index>(points.size()));
    for (std::size_t i = 0; i < points.size(); ++i)
        vertices.col(static_cast<Eigen::Index>(i)) = points[i];
    return vertices;
}

inline void load_trees(const std::filesystem::path& path, const Terrain& terrain,
    std::uint32_t sides, std::vector<ObstacleDefinition>& result)
{
    std::ifstream input(path);
    if (!input) fail(path, 0, "cannot open tree list");
    std::size_t row = 0;
    for (std::string line; std::getline(input, line);) {
        ++row;
        if (ignored(line)) continue;
        const auto fields = whitespace_fields(line);
        if (fields.size() != 8 && fields.size() != 10)
            fail(path, row, "tree row requires 8 columns (or legacy 10 with zero drag)");
        std::array<Real, 10> values{};
        for (std::size_t i = 0; i < fields.size(); ++i)
            values[i] = number(fields[i], path, row, "tree column " + std::to_string(i + 1));
        if (fields.size() == 10 && (values[8] != Real(0) || values[9] != Real(0)))
            fail(path, row, "unsupported legacy tree drag: last two columns must be zero");
        if (values[2] <= Real(0) || values[3] <= Real(0) || values[4] < Real(0))
            fail(path, row, "tree height/base diameter must be positive and top diameter nonnegative");
        ObstacleDefinition definition;
        definition.kind = ObstacleDefinition::Kind::Tree;
        definition.sourcePath = path;
        definition.sourceRow = row;
        definition.height = values[2];
        definition.diameterBase = values[3];
        definition.diameterTop = values[4];
        definition.material = { values[5], values[6], values[7] };
        check_material(definition.material, path, row);
        definition.origin = Vec3(values[0], values[1], terrain_height(terrain, values[0], values[1], path, row));
        definition.verticesK.resize(3, static_cast<Eigen::Index>(sides) * 2);
        const Real twoPi = Real(2) * std::acos(Real(-1));
        for (std::uint32_t i = 0; i < sides; ++i) {
            const Real angle = twoPi * (Real(i) / Real(sides));
            const Real c = std::cos(angle), s = std::sin(angle);
            definition.verticesK.col(i) = Vec3(values[3] / Real(2) * c, values[3] / Real(2) * s, 0);
            definition.verticesK.col(static_cast<Eigen::Index>(sides) + i)
                = Vec3(values[4] / Real(2) * c, values[4] / Real(2) * s, values[2]);
        }
        result.push_back(std::move(definition));
    }
    if (input.bad()) fail(path, row, "error reading tree list");
}

inline void load_custom(const std::filesystem::path& path, const Terrain& terrain,
    std::vector<ObstacleDefinition>& result)
{
    std::ifstream input(path);
    if (!input) fail(path, 0, "cannot open custom obstacle list");
    const std::array<std::string, 6> names{ "shape", "x", "y", "mu", "energy_threshold", "restitution" };
    std::size_t row = 0;
    for (std::string line; std::getline(input, line);) {
        ++row;
        if (ignored(line)) continue;
        const auto fields = custom_fields(line, path, row);
        if (fields.size() != names.size())
            fail(path, row, "custom obstacle row requires 6 columns: shape X Y mu energy_threshold restitution");
        const auto required = [&](std::size_t i) { return number(fields[i], path, row, names[i]); };
        ObstacleDefinition definition;
        definition.kind = ObstacleDefinition::Kind::Custom;
        definition.sourcePath = path;
        definition.sourceRow = row;
        if (fields[0].empty()) fail(path, row, "shape path must not be empty");
        definition.shapePath = std::filesystem::path(fields[0]);
        if (definition.shapePath.is_relative()) definition.shapePath = path.parent_path() / definition.shapePath;
        definition.shapePath = definition.shapePath.lexically_normal();
        const Real x = required(1), y = required(2);
        definition.material = { required(3), required(4), required(5) };
        check_material(definition.material, path, row);
        definition.origin = Vec3(x, y, terrain_height(terrain, x, y, path, row));
        definition.verticesK = load_points(definition.shapePath);
        result.push_back(std::move(definition));
    }
    if (input.bad()) fail(path, row, "error reading custom obstacle list");
}

} // namespace obstacle_io_detail

// Trees precede custom obstacles; list/row order and original local shape coordinates are retained.
// Invalid input throws std::runtime_error, with file and physical line for input errors.
inline std::vector<ObstacleDefinition> load_obstacle_definitions(
    const ObstacleInputConfig& config, const Terrain& terrain)
{
    if (!std::isfinite(config.gridCellSize) || config.gridCellSize <= Real(0))
        throw std::runtime_error("obstacle gridCellSize must be finite and positive");
    if (config.treeSides < 3
        || static_cast<std::uint64_t>(config.treeSides)
            > static_cast<std::uint64_t>(std::numeric_limits<Eigen::Index>::max()) / 2)
        throw std::runtime_error("obstacle treeSides must be at least 3 and fit the vertex matrix");
    std::vector<ObstacleDefinition> result;
    for (const auto& path : config.treeLists)
        obstacle_io_detail::load_trees(path, terrain, config.treeSides, result);
    for (const auto& path : config.customLists)
        obstacle_io_detail::load_custom(path, terrain, result);
    return result;
}
