#include "config_io.hpp"

#include <iostream>
#include <limits>

namespace {

void write_file(const fs::path& path, const std::string& text)
{
    std::ofstream file(path);
    file << text;
    if (!file) throw std::runtime_error("cannot write parser test input");
}

void check(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) return 1;
    try {
        const auto identity=(Eigen::Matrix<Real,4,1>()<<1,0,0,0).finished();
        for (std::uint64_t seed:{std::uint64_t(0),std::uint64_t(12345),
            std::numeric_limits<std::uint64_t>::max()}) {
            const auto single=make_release_quaternion_wxyz(1,seed);
            check((single.array()==identity.array()).all(),
                "one release orientation must be exactly identity for every seed");
            for (std::uint32_t count:{2u,3u,100u}) {
                std::mt19937_64 rng(seed);
                const auto expected=make_random_quaternion_wxyz(rng);
                const auto actual=make_release_quaternion_wxyz(count,seed);
                check((actual.array()==expected.array()).all(),
                    "multiple release orientations must preserve the existing random sampler");
                check(std::abs(actual.squaredNorm()-Real(1))<Real(1e-12),
                    "random release orientation must remain a unit quaternion");
            }
        }
        const fs::path directory(argv[1]);
        fs::create_directories(directory);
        write_file(directory / "rocks.txt", "unused.pts\n");
        write_file(directory / "points.txt", "0 0 0\n");
        auto load = [&](const std::string& release, const std::string& simulation, const std::string& roughness) {
            const std::string xml = R"xml(
<rockfall3d/>
<terrain dem="unused.tif"><interaction type="coulomb_friction" mu="0.5"/></terrain>
<rocks list="rocks.txt" density="2500" random_orientations="1"/>
<stop max_time="1" max_steps="1000" settle_min_steps="100" settle_linear_speed="0.1" settle_angular_speed="0.1"/>
<integrator type="schweizer"/>
<solver type="sor-prox" alpha="1" atol="1e-8" rtol="1e-6" maxiter="1000"/>
<output><shape metric="deposition"/></output>
)xml" + release + "\n<simulation dt=\"0.002\" output_dir=\"output\" " + simulation + "/>\n" + roughness;
            const auto path = directory / "scenario.xml";
            write_file(path, xml);
            return load_batch_simulation_config(path);
        };
        auto config = load("<release list=\"points.txt\" seed=\"18446744073709551615\"/>", "",
            "<roughness raster=\"unused.tif\" step_func=\"smootherstep\" seed=\"0\"/>");
        check(config.orientationSeed == std::numeric_limits<std::uint64_t>::max(), "release seed lost uint64 precision");
        check(config.roughnessSeed == 0, "zero roughness seed must remain specified");
        check(config.startPointsPath == (directory / "points.txt").lexically_normal(), "release list path resolution");
        check(config.roughnessStepFunc == StepFunc::Smootherstep, "roughness interpolation still parsed");

        config = load("<starts list=\"points.txt\"/>", "orientation_seed=\"12\" roughness_seed=\"34\"", "");
        check(config.orientationSeed == 12 && config.roughnessSeed == 34, "legacy dedicated seeds changed");
        config = load("<release list=\"points.txt\"/>", "random_seed=\"56\"", "");
        check(config.orientationSeed == 56 && config.roughnessSeed == 56, "legacy shared fallback changed");
        config = load("<release list=\"points.txt\" seed=\"0\"/>",
            "random_seed=\"56\" orientation_seed=\"12\" roughness_seed=\"34\"",
            "<roughness raster=\"unused.tif\" seed=\"18446744073709551615\"/>");
        check(config.orientationSeed == 0 && config.roughnessSeed == std::numeric_limits<std::uint64_t>::max(),
            "component seeds must override simulation seeds");
        config = load("<release list=\"points.txt\"/>", "", "");
        check(!config.orientationSeed && !config.roughnessSeed, "omitted seeds must stay unspecified");

        for (const std::string seed : { "", "-1", "18446744073709551616", "1.5", "nan", "12abc" }) {
            for (bool onRelease : { false, true }) {
                bool rejected = false;
                try {
                    load(onRelease ? "<release list=\"points.txt\" seed=\"" + seed + "\"/>" : "<release list=\"points.txt\"/>", "",
                        onRelease ? "" : "<roughness raster=\"unused.tif\" seed=\"" + seed + "\"/>");
                }
                catch (const std::runtime_error&) { rejected = true; }
                check(rejected, "invalid seed accepted");
            }
        }
        bool rejected = false;
        try { load("<release list=\"points.txt\"/><starts list=\"points.txt\"/>", "", ""); }
        catch (const std::runtime_error&) { rejected = true; }
        check(rejected, "ambiguous release/starts definitions accepted");
        config=load("<release list=\"points.txt\"/>","",
            "<obstacles grid_cell_size=\"7\" tree_sides=\"16\" contact_log=\"true\">"
            "<trees list=\"a.txt\"/><trees list=\"b.txt\"/><custom list=\"objects.txt\"/></obstacles>");
        check(config.obstacles.treeLists.size()==2 && config.obstacles.customLists.size()==1
            && config.obstacles.contactLog && config.obstacles.gridCellSize==7 && config.obstacles.treeSides==16,
            "obstacle lists/settings not parsed");
        check(config.obstacles.customLists[0]==(directory/"objects.txt").lexically_normal(),
            "obstacle list paths must resolve relative to XML");
        for (const std::string block:{
            "<obstacles grid_cell_size=\"0\"/>", "<obstacles tree_sides=\"3\"/>",
            "<obstacles contact_log=\"maybe\"/>", "<obstacles typo=\"1\"/>",
            "<obstacles/><obstacles/>", "<obstacles><tree list=\"a\"/></obstacles>",
            "<obstacles><trees list=\"\"/></obstacles>", "<obstacles>"}) {
            bool invalid=false;
            try { load("<release list=\"points.txt\"/>","",block); }
            catch (const std::runtime_error&) { invalid=true; }
            check(invalid,"invalid obstacle XML accepted");
        }
        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
