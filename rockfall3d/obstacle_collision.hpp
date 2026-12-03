#pragma once
#include "obstacle_io.hpp"

#include <memory>
#include <ostream>

// Rock-side witness point and obstacle-outward frame. Geometry queries never
// apply impulses; the existing nonsmooth solver supplies impulseWorld later.
struct ObstacleContact
{
    std::size_t objectIndex{};
    Vec3 pointK = Vec3::Zero();
    Vec3 normal = Vec3::UnitZ(), tangent1 = Vec3::UnitX(), tangent2 = Vec3::UnitY();
    Real gap{};
    Vec3 impulseWorld = Vec3::Zero();
};

struct ObstacleHit
{
    std::size_t objectIndex{}, contactBegin{}, contactCount{};
    bool ignored{};
};

// Owned by a worker, reset between trajectories. No Bullet types escape the adapter.
struct ObstacleQueryWorkspace
{
    ObstacleQueryWorkspace();
    ~ObstacleQueryWorkspace();
    struct Scratch;
    std::unique_ptr<Scratch> scratch;
    std::vector<ObstacleContact> contacts, previous;
    std::vector<ObstacleHit> hits;
    std::vector<std::size_t> candidates;
    std::vector<unsigned char> matched;
    std::uint64_t narrowphaseQueries{};

    void beginTrajectory()
    {
        contacts.clear(); previous.clear(); hits.clear(); candidates.clear();
        narrowphaseQueries = 0;
    }
};

/// Immutable static geometry shared by all workers. Bullet remains an internal
/// collision-only backend; contact/impact laws are resolved by the time stepper.
class ObstacleScene
{
public:
    ObstacleScene(std::vector<ObstacleDefinition> definitions,
        const std::vector<MatX>& rockVertices, const ObstacleInputConfig& settings);
    ~ObstacleScene();
    ObstacleScene(const ObstacleScene&) = delete;
    ObstacleScene& operator=(const ObstacleScene&) = delete;

    static bool supported() noexcept;
    bool empty() const noexcept;
    std::size_t size() const noexcept;
    bool hasEnergyThreshold() const noexcept;
    const ObstacleDefinition& object(std::size_t index) const;
    /// Query a midpoint pose: body-to-world rotation, world position in metres,
    /// incoming total kinetic energy in joules, and worker-owned scratch/cache.
    void query(std::size_t rockIndex, const Mat3& rotation, const Vec3& position,
        Real incomingEnergy, ObstacleQueryWorkspace& workspace) const;
    void writeScene(const std::filesystem::path& outputDirectory, const std::string& crs) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

void write_obstacle_contact_header(std::ostream& output);
void write_obstacle_contacts(std::ostream& output, std::size_t runIndex, Real time,
    const Mat3& rotation, const ObstacleQueryWorkspace& workspace);
