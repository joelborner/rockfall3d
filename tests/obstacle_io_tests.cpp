#include "obstacle_io.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

namespace fs = std::filesystem;

void check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

bool close(Real actual, Real expected)
{
    return std::abs(actual - expected) <= Real(100) * std::numeric_limits<Real>::epsilon()
        * std::max(Real(1), std::abs(expected));
}

void write_file(const fs::path& path, const std::string& contents)
{
    std::ofstream output(path);
    output << contents;
    if (!output) throw std::runtime_error("cannot write obstacle parser test input");
}

template<class Function>
void rejects(Function action, const char* expected)
{
    try { action(); }
    catch (const std::runtime_error& error) {
        if (std::string(error.what()).find(expected) != std::string::npos) return;
        throw std::runtime_error(std::string("unexpected diagnostic: ") + error.what());
    }
    throw std::runtime_error(std::string("invalid input accepted; expected: ") + expected);
}

Terrain synthetic_terrain()
{
    Terrain terrain;
    terrain.nx = terrain.ny = 3;
    terrain.xll = 10;
    terrain.yll = 20;
    terrain.cell = 2;
    terrain.invCell = Real(0.5);
    terrain.xmax = 14;
    terrain.ymax = 24;
    terrain.z.resize(3, 3);
    // Bilinear term distinguishes interpolation from nearest-cell sampling.
    terrain.z << 100, 104, 108,
                 110, 118, 126,
                 120, 132, 144;
    terrain.roughnessCellSize = 1;
    terrain.roughnessNx = terrain.roughnessNy = 1;
    terrain.roughnessClassParams.push_back({ Real(100), Real(0.01), 0, 0, StepFunc::Linear });
    terrain.roughnessCellClass.resize(1, 1);
    terrain.roughnessCellClass(0, 0) = 1;
    return terrain;
}

void test_trees(const fs::path& directory, const Terrain& terrain)
{
    ObstacleInputConfig config;
    check(config.treeSides == 32 && close(config.gridCellSize, 10) && !config.contactLog,
        "input config defaults");
    validate_material(ObstacleMaterial{});
    const auto path = directory / "trees.txt";
    config.treeLists = { path };
    write_file(path, "# trees\n\n11 21 8 2 1 0.6 12 0.25\n14 24 4 1 0 0 0 1 0 -0\n");
    auto definitions = load_obstacle_definitions(config, terrain);
    check(definitions.size() == 2, "8/10-column trees were not loaded");
    const auto& tree = definitions[0];
    check(tree.kind == ObstacleDefinition::Kind::Tree && tree.sourcePath == path
        && tree.sourceRow == 3 && tree.shapePath.empty(), "tree provenance");
    check(tree.verticesK.rows() == 3 && tree.verticesK.cols() == 64, "default two-ring tree hull");
    check(close(tree.origin.x(), 11) && close(tree.origin.y(), 21) && close(tree.origin.z(), 108),
        "tree base must use bilinear DEM without roughness");
    check(close(tree.height, 8) && close(tree.diameterBase, 2) && close(tree.diameterTop, 1),
        "tree dimensions");
    check(close(tree.material.mu, Real(0.6)) && close(tree.material.energyThreshold, 12)
        && close(tree.material.restitution, Real(0.25)), "tree material");
    check(tree.orientation.isApprox(Quat::Identity()), "tree orientation");
    check(close(tree.verticesK(0, 0), 1) && close(tree.verticesK(2, 0), 0)
        && close(tree.verticesK(0, 32), Real(0.5)) && close(tree.verticesK(2, 32), 8),
        "frustum local coordinates");
    check(close(definitions[1].origin.z(), 144), "DEM upper boundary");
    check(definitions[1].verticesK.topRows(2).rightCols(32).isZero()
        && definitions[1].verticesK.bottomRows(1).rightCols(32).isConstant(4), "zero top diameter cone");
    config.treeSides = 4;
    check(load_obstacle_definitions(config, terrain)[0].verticesK.cols() == 8, "configured treeSides");

    for (const auto& text : {
        "11 21 8 2 1 0.5 0 0 1 0\n", "11 21 8 2 1 0.5 0 0 0 0.01\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "unsupported legacy tree drag");
    }
    for (const auto& text : { "11 21 8 2 1 0.5 0\n", "11 21 8 2 1 0.5 0 0 0\n",
        "11 21 8 2 1 0.5 0 0 0 0 0\n", "11 21 8 2 1 0.5 0 0 # inline comment\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "requires 8 columns");
    }
    for (const auto& text : { "11 21 0 2 1 0.5 0 0\n", "11 21 -1 2 1 0.5 0 0\n",
        "11 21 8 0 1 0.5 0 0\n", "11 21 8 2 -1 0.5 0 0\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "diameter");
    }
    for (const auto& text : { "nan 21 8 2 1 0.5 0 0\n", "11 21 inf 2 1 0.5 0 0\n",
        "11 21 8 2 1 0.5 0 0oops\n", "11 21 8 2 1 0.5 0 0 0 nan\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "number");
    }
    for (const auto& text : { "11 21 8 2 1 -1 0 0\n", "11 21 8 2 1 0.5 -1 0\n",
        "11 21 8 2 1 0.5 0 2\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "obstacle");
    }
    for (const auto& text : { "9 21 8 2 1 0.5 0 0\n", "11 25 8 2 1 0.5 0 0\n" }) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "outside DEM bounds");
    }
    write_file(path, "11 21 8 2 1 0.5 0 0\n");
    auto nodata = terrain;
    nodata.z(1, 1) = std::numeric_limits<Real>::quiet_NaN();
    rejects([&] { load_obstacle_definitions(config, nodata); }, "nodata");
    rejects([&] { load_obstacle_definitions(config, Terrain{}); }, "invalid DEM geometry");
    config.treeSides = 2;
    rejects([&] { load_obstacle_definitions(config, terrain); }, "treeSides");
    config.treeSides = 32;
    config.gridCellSize = 0;
    rejects([&] { load_obstacle_definitions(config, terrain); }, "gridCellSize");
    config.gridCellSize = std::numeric_limits<Real>::infinity();
    rejects([&] { load_obstacle_definitions(config, terrain); }, "gridCellSize");
}

void test_materials()
{
    for (const auto material : { ObstacleMaterial{ -1, 0, 0 }, ObstacleMaterial{ 0, -1, 0 },
        ObstacleMaterial{ 0, 0, -1 }, ObstacleMaterial{ 0, 0, Real(1.01) },
        ObstacleMaterial{ std::numeric_limits<Real>::quiet_NaN(), 0, 0 },
        ObstacleMaterial{ 0, std::numeric_limits<Real>::infinity(), 0 },
        ObstacleMaterial{ 0, 0, std::numeric_limits<Real>::quiet_NaN() } })
        rejects([&] { validate_material(material); }, "obstacle");
}

void test_custom(const fs::path& directory, const Terrain& terrain)
{
    const auto shapes = directory / "shapes";
    fs::create_directories(shapes);
    const auto shape = shapes / "off center, hull.pts";
    const std::string points = "# asymmetric untranslated tetrahedron\n2 3 4\n4 3 4\n2 6 4\n2 3 8\n";
    write_file(shape, points);
    const auto path = directory / "custom.txt";
    const std::string shapeField = "\"shapes/off center, hull.pts\"";
    ObstacleInputConfig config;
    config.customLists = { path };
    write_file(path, "# custom\n\n" + shapeField + " 11 21 0.5 2 0.1\n");
    auto definitions = load_obstacle_definitions(config, terrain);
    check(definitions.size() == 1, "custom obstacle count");
    const auto& custom = definitions[0];
    check(custom.kind == ObstacleDefinition::Kind::Custom && custom.sourcePath == path
        && custom.sourceRow == 3 && custom.shapePath == shape.lexically_normal(), "custom provenance/path");
    check(close(custom.origin.z(), 108) && custom.orientation.isApprox(Quat::Identity()),
        "DEM elevation and unrotated local geometry");
    check(close(custom.material.mu, Real(0.5)) && close(custom.material.energyThreshold, 2)
        && close(custom.material.restitution, Real(0.1)), "custom material columns");
    check(custom.verticesK.rows() == 3 && custom.verticesK.cols() == 4
        && custom.verticesK.col(0).isApprox(Vec3(2, 3, 4))
        && custom.verticesK.col(3).isApprox(Vec3(2, 3, 8)), "custom points must not be recentered");

    const auto secondList = directory / "custom_second.txt";
    write_file(secondList, "\"" + fs::absolute(shape).string() + "\"\t12 22 0.5 0 0\n");
    config.customLists.push_back(secondList);
    const auto treeList = directory / "ordered_trees.txt";
    const auto otherTreeList = directory / "ordered_trees_second.txt";
    write_file(treeList, "11 21 8 2 1 0.5 0 0\n");
    write_file(otherTreeList, "12 22 9 2 1 0.5 0 0\n");
    config.treeLists = { treeList, otherTreeList };
    definitions = load_obstacle_definitions(config, terrain);
    check(definitions.size() == 4 && definitions[0].sourcePath == treeList
        && definitions[1].sourcePath == otherTreeList && definitions[2].sourcePath == path
        && definitions[3].sourcePath == secondList, "tree/custom list ordering");
    check(definitions[3].shapePath == fs::absolute(shape).lexically_normal(), "absolute shape path");
}

void test_custom_errors(const fs::path& directory, const Terrain& terrain)
{
    const auto path = directory / "invalid.txt";
    const auto shape = directory / "invalid.pts";
    const std::string row = "invalid.pts 11 21 0.5 0 0";
    const std::string points = "0 0 0\n1 0 0\n0 1 0\n0 0 1\n";
    write_file(shape, points);
    ObstacleInputConfig config;
    config.customLists = { path };
    const auto invalid = [&](const std::string& text, const char* error) {
        write_file(path, text);
        rejects([&] { load_obstacle_definitions(config, terrain); }, error);
    };
    invalid(row + " extra\n", "requires 6 columns");
    invalid("invalid.pts 11 21 0.5 0\n", "requires 6 columns");
    invalid("shape,x,y,mu,energy_threshold,restitution\n", "requires 6 columns");
    invalid("\"invalid.pts 11 21 0.5 0 0\n", "unterminated");
    invalid("\"invalid.pts\"junk 11 21 0.5 0 0\n", "after quoted");
    invalid("invalid\".pts 11 21 0.5 0 0\n", "unquoted");
    invalid("\"\" 11 21 0.5 0 0\n", "shape path");
    invalid("invalid.pts 11 21 nan 0 0\n", "number");
    invalid("invalid.pts 11 21 -1 0 0\n", "mu");
    invalid("invalid.pts 11 21 0 -1 0\n", "energy_threshold");
    invalid("invalid.pts 11 21 0 0 2\n", "restitution");
    invalid("invalid.pts 9 21 0 0 0\n", "outside DEM");
    invalid(row + " 0 1 0 0 0\n", "requires 6 columns");
    write_file(path, "# empty lists are valid\n\n");
    check(load_obstacle_definitions(config, terrain).empty(), "empty custom list");
    const auto fields = obstacle_io_detail::custom_fields("\"C:\\shapes\\wall one.pts\" 11 21 0.5 0 0", path, 1);
    check(fields.size() == 6 && fields[0] == "C:\\shapes\\wall one.pts", "Windows path backslashes must remain literal");
    write_file(path, row + "\n");
    for (const auto& badPoints : { "0 0 0\n1 0 0\n0 1 0\n", "0 0 0 extra\n",
        "0 0\n", "0 0 nan\n", "0 0 inf\n" }) {
        write_file(shape, badPoints);
        rejects([&] { load_obstacle_definitions(config, terrain); }, "invalid.pts:");
    }
    write_file(shape, points);
    auto nodata = terrain;
    nodata.z(0, 0) = std::numeric_limits<Real>::quiet_NaN();
    rejects([&] { load_obstacle_definitions(config, nodata); }, "nodata");
    write_file(path, "missing.pts 11 21 0 0 0\n");
    rejects([&] { load_obstacle_definitions(config, terrain); }, "cannot open custom shape");
    write_file(path, "invalid.obj 11 21 0 0 0\n");
    rejects([&] { load_obstacle_definitions(config, terrain); }, ".pts");
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: obstacle_io_tests WORKDIR\n";
        return 1;
    }
    try {
        const fs::path directory(argv[1]);
        fs::create_directories(directory);
        const auto terrain = synthetic_terrain();
        check(load_obstacle_definitions(ObstacleInputConfig{}, terrain).empty(), "empty configuration");
        test_materials();
        test_trees(directory, terrain);
        test_custom(directory, terrain);
        test_custom_errors(directory, terrain);
        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
