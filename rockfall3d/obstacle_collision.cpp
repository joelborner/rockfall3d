#include "obstacle_collision.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <stdexcept>

#ifdef ROCKFALL3D_WITH_OBSTACLES
#include <BulletCollision/CollisionShapes/btConvexHullShape.h>
#include <BulletCollision/CollisionShapes/btConvexPolyhedron.h>
#include <BulletCollision/NarrowPhaseCollision/btGjkPairDetector.h>
#include <BulletCollision/NarrowPhaseCollision/btGjkEpaPenetrationDepthSolver.h>
#include <BulletCollision/NarrowPhaseCollision/btPointCollector.h>
#include <BulletCollision/NarrowPhaseCollision/btPolyhedralContactClipping.h>
#include <BulletCollision/NarrowPhaseCollision/btVoronoiSimplexSolver.h>
static_assert(sizeof(btScalar) == sizeof(double), "Bullet must be built with double precision");
#endif

namespace {
std::string csv(const std::string& text)
{
    std::string result = "\"";
    for (char c : text) { if (c == '"') result += '"'; result += c; }
    return result + '"';
}

struct Bounds
{
    Vec3 lower = Vec3::Constant(std::numeric_limits<Real>::infinity());
    Vec3 upper = -Vec3::Constant(std::numeric_limits<Real>::infinity());
    void add(const Vec3& p) { lower = lower.cwiseMin(p); upper = upper.cwiseMax(p); }
    bool overlaps(const Bounds& b) const
    { return (lower.array() <= b.upper.array()).all() && (upper.array() >= b.lower.array()).all(); }
};

std::int64_t grid_coordinate(Real x, Real cell)
{
    const Real value = std::floor(x / cell);
    // Leave ample room for inclusive loop bounds; also reject unreasonable input.
    if (!std::isfinite(value) || std::abs(value) > Real(1e12))
        throw std::runtime_error("obstacle grid coordinate outside supported range");
    return static_cast<std::int64_t>(value);
}

#ifdef ROCKFALL3D_WITH_OBSTACLES
btVector3 to_bt(const Vec3& p) { return btVector3(p.x(), p.y(), p.z()); }
Vec3 from_bt(const btVector3& p) { return Vec3(p.x(), p.y(), p.z()); }
btTransform transform(const Mat3& r, const Vec3& p)
{
    return btTransform(btMatrix3x3(r(0,0),r(0,1),r(0,2),r(1,0),r(1,1),r(1,2),r(2,0),r(2,1),r(2,2)), to_bt(p));
}
std::unique_ptr<btConvexHullShape> shape(const MatX& vertices)
{
    auto result = std::make_unique<btConvexHullShape>();
    result->setMargin(btScalar(0));
    for (Eigen::Index i = 0; i < vertices.cols(); ++i)
        result->addPoint(to_bt(vertices.col(i)), false);
    result->recalcLocalAabb();
    if (!result->initializePolyhedralFeatures() || !result->getConvexPolyhedron()
        || result->getConvexPolyhedron()->m_faces.size() < 4)
        throw std::runtime_error("obstacle collision requires a nondegenerate 3D convex hull");
    return result;
}

btScalar face_alignment(const btConvexPolyhedron& hull, const btTransform& pose,
    const btVector3& direction)
{
    btScalar best=-1;
    for (int i=0;i<hull.m_faces.size();++i) {
        const auto& plane=hull.m_faces[i].m_plane;
        const btVector3 normal=pose.getBasis()*btVector3(plane[0],plane[1],plane[2]);
        best=btMax(best,normal.dot(direction));
    }
    return best;
}
#endif
} // namespace

struct ObstacleScene::Impl
{
    std::vector<ObstacleDefinition> objects;
    std::vector<Bounds> objectBounds, rockBounds;
    std::vector<Real> rockRadii;
    std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::size_t>> grid;
    std::vector<std::size_t> custom;
    std::vector<std::size_t> cellOffsets, cellObjects;
    Vec3 origin = Vec3::Zero();
    Real cell{};
    std::uint32_t sides{};
    std::int64_t minX{}, maxX{}, minY{}, maxY{};
    bool hasTrees{};
    bool energyThreshold{};
#ifdef ROCKFALL3D_WITH_OBSTACLES
    std::vector<std::unique_ptr<btConvexHullShape>> objectShapes, rockShapes;
#endif
};

struct ObstacleQueryWorkspace::Scratch
{
#ifdef ROCKFALL3D_WITH_OBSTACLES
    btVertexArray clip1, clip2;
    btVoronoiSimplexSolver simplex;
    btGjkEpaPenetrationDepthSolver penetration;
#endif
};
ObstacleQueryWorkspace::ObstacleQueryWorkspace() = default;
ObstacleQueryWorkspace::~ObstacleQueryWorkspace() = default;

ObstacleScene::~ObstacleScene() = default;
bool ObstacleScene::supported() noexcept
{
#ifdef ROCKFALL3D_WITH_OBSTACLES
    return true;
#else
    return false;
#endif
}
bool ObstacleScene::empty() const noexcept { return impl_->objects.empty(); }
std::size_t ObstacleScene::size() const noexcept { return impl_->objects.size(); }
bool ObstacleScene::hasEnergyThreshold() const noexcept { return impl_->energyThreshold; }
const ObstacleDefinition& ObstacleScene::object(std::size_t i) const { return impl_->objects.at(i); }

ObstacleScene::ObstacleScene(std::vector<ObstacleDefinition> definitions,
    const std::vector<MatX>& rocks, const ObstacleInputConfig& settings)
    : impl_(std::make_unique<Impl>())
{
    auto& s = *impl_;
    s.objects = std::move(definitions);
    s.cell = settings.gridCellSize;
    s.sides = settings.treeSides;
    if (empty()) return;
    if (!supported()) throw std::runtime_error("this executable was built without obstacle support");
    if (!std::isfinite(s.cell) || s.cell <= Real(0)) throw std::runtime_error("invalid obstacle grid cell size");
    s.origin = s.objects.front().origin;
    for (const auto& item : s.objects) {
        s.energyThreshold = s.energyThreshold || item.material.energyThreshold > Real(0);
        Bounds b;
        const Mat3 rotation = item.orientation.toRotationMatrix();
        for (Eigen::Index v = 0; v < item.verticesK.cols(); ++v)
            b.add(rotation * item.verticesK.col(v) + (item.origin - s.origin));
        s.objectBounds.push_back(b);
#ifdef ROCKFALL3D_WITH_OBSTACLES
        s.objectShapes.push_back(shape(item.verticesK));
#endif
        const std::size_t id = s.objectBounds.size() - 1;
        if (item.kind == ObstacleDefinition::Kind::Custom) { s.custom.push_back(id); continue; }
        const auto x0 = grid_coordinate(b.lower.x(), s.cell), x1 = grid_coordinate(b.upper.x(), s.cell);
        const auto y0 = grid_coordinate(b.lower.y(), s.cell), y1 = grid_coordinate(b.upper.y(), s.cell);
        if ((x1 - x0 + 1) * Real(y1 - y0 + 1) > Real(1e6))
            throw std::runtime_error("tree covers too many grid cells; increase grid_cell_size");
        if (!s.hasTrees) { s.minX=x0; s.maxX=x1; s.minY=y0; s.maxY=y1; s.hasTrees=true; }
        s.minX=std::min(s.minX,x0); s.maxX=std::max(s.maxX,x1);
        s.minY=std::min(s.minY,y0); s.maxY=std::max(s.maxY,y1);
        for (auto x=x0; x<=x1; ++x) for (auto y=y0; y<=y1; ++y) s.grid[{x,y}].push_back(id);
    }
    // Compact direct-index grid for ordinary forests. Sparse fallback avoids a
    // large empty allocation when imported forests are extremely far apart.
    const Real cells=(s.maxX-s.minX+Real(1))*(s.maxY-s.minY+Real(1));
    if (s.hasTrees && cells<=Real(1e6)) {
        s.cellOffsets.reserve(static_cast<std::size_t>(cells)+1);
        for (auto y=s.minY;y<=s.maxY;++y) for (auto x=s.minX;x<=s.maxX;++x) {
            s.cellOffsets.push_back(s.cellObjects.size());
            const auto it=s.grid.find({x,y});
            if (it!=s.grid.end()) s.cellObjects.insert(s.cellObjects.end(),it->second.begin(),it->second.end());
        }
        s.cellOffsets.push_back(s.cellObjects.size()); s.grid.clear();
    }
    for (const auto& vertices : rocks) {
        Bounds b;
        Real radius=0;
        for (Eigen::Index v=0; v<vertices.cols(); ++v) { b.add(vertices.col(v)); radius=std::max(radius,vertices.col(v).norm()); }
        s.rockBounds.push_back(b); s.rockRadii.push_back(radius);
#ifdef ROCKFALL3D_WITH_OBSTACLES
        s.rockShapes.push_back(shape(vertices));
#endif
    }
}

void ObstacleScene::query(std::size_t rockIndex, const Mat3& rotation, const Vec3& position,
    Real energy, ObstacleQueryWorkspace& ws) const
{
    ws.contacts.swap(ws.previous); ws.contacts.clear(); ws.hits.clear(); ws.candidates.clear();
    if (empty()) return;
    const auto& s = *impl_;
    const auto& local = s.rockBounds.at(rockIndex);
    const Vec3 center = rotation * ((local.lower + local.upper) * Real(0.5)) + (position - s.origin);
    const Vec3 extents = rotation.cwiseAbs() * ((local.upper - local.lower) * Real(0.5));
    Bounds box; box.lower=center-extents; box.upper=center+extents;
    if (s.hasTrees) {
        const auto x0=std::max(s.minX,grid_coordinate(box.lower.x(),s.cell));
        const auto x1=std::min(s.maxX,grid_coordinate(box.upper.x(),s.cell));
        const auto y0=std::max(s.minY,grid_coordinate(box.lower.y(),s.cell));
        const auto y1=std::min(s.maxY,grid_coordinate(box.upper.y(),s.cell));
        if (x0<=x1 && y0<=y1 && (x1 - x0 + Real(1)) * (y1 - y0 + Real(1)) > Real(1e6))
            throw std::runtime_error("rock query covers too many obstacle cells");
        for (auto x=x0; x<=x1; ++x) for (auto y=y0; y<=y1; ++y) {
            if (!s.cellOffsets.empty()) {
                const auto index=static_cast<std::size_t>((y-s.minY)*(s.maxX-s.minX+1)+(x-s.minX));
                ws.candidates.insert(ws.candidates.end(),s.cellObjects.begin()+s.cellOffsets[index],s.cellObjects.begin()+s.cellOffsets[index+1]);
            } else {
                const auto it=s.grid.find({x,y});
                if (it!=s.grid.end()) ws.candidates.insert(ws.candidates.end(),it->second.begin(),it->second.end());
            }
        }
    }
    ws.candidates.insert(ws.candidates.end(),s.custom.begin(),s.custom.end());
    std::sort(ws.candidates.begin(),ws.candidates.end());
    ws.candidates.erase(std::unique(ws.candidates.begin(),ws.candidates.end()),ws.candidates.end());
    ws.matched.assign(ws.previous.size(),0);
#ifdef ROCKFALL3D_WITH_OBSTACLES
    if (!ws.scratch) ws.scratch=std::make_unique<ObstacleQueryWorkspace::Scratch>();
    const btTransform rockPose=transform(rotation,position-s.origin);
    const Real matchTolerance=std::max(Real(1e-8),s.rockRadii[rockIndex]*Real(1e-3));
    for (auto id : ws.candidates) {
        if (!box.overlaps(s.objectBounds[id])) continue;
        ++ws.narrowphaseQueries;
        const auto& object=s.objects[id];
        const btTransform obstaclePose=transform(object.orientation.toRotationMatrix(),object.origin-s.origin);
        ws.scratch->simplex.reset();
        btGjkPairDetector detector(s.rockShapes[rockIndex].get(),s.objectShapes[id].get(),&ws.scratch->simplex,&ws.scratch->penetration);
        btDiscreteCollisionDetectorInterface::ClosestPointInput input;
        input.m_transformA=rockPose; input.m_transformB=obstaclePose;
        input.m_maximumDistanceSquared=BT_LARGE_FLOAT;
        btPointCollector nearest;
        detector.getClosestPoints(input,nearest,nullptr);
        if (!nearest.m_hasResult || !std::isfinite(nearest.m_distance))
            throw std::runtime_error("Bullet narrowphase failed for obstacle " + std::to_string(id+1));
        if (nearest.m_distance>btScalar(0)) continue;
        if (!std::isfinite(nearest.m_normalOnBInWorld.length2()) || nearest.m_normalOnBInWorld.length2()<btScalar(0.5))
            throw std::runtime_error("Bullet returned an invalid contact normal");
        const bool ignored=object.material.energyThreshold>Real(0) && energy>object.material.energyThreshold;
        const std::size_t begin=ws.contacts.size();
        struct Collector final : btDiscreteCollisionDetectorInterface::Result {
            ObstacleQueryWorkspace& ws;
            const btTransform& rockPose;
            std::size_t id;
            bool ignored;
            bool reversed{};
            std::size_t count{};
            Collector(ObstacleQueryWorkspace& w,const btTransform& pose,std::size_t i,bool skip):ws(w),rockPose(pose),id(i),ignored(skip){}
            void setShapeIdentifiersA(int,int) override {}
            void setShapeIdentifiersB(int,int) override {}
            void addContactPoint(const btVector3& n,const btVector3& pB,btScalar gap) override {
                if (gap>btScalar(0)) return;
                if (!std::isfinite(gap)) throw std::runtime_error("invalid obstacle contact gap");
                ++count;
                if (ignored) return;
                ObstacleContact contact;
                contact.objectIndex=id;
                contact.normal=from_bt(reversed ? -n : n).normalized();
                // With the obstacle as reference A, Bullet's B point is already
                // on the rock. Otherwise reconstruct A only for an aligned face.
                contact.pointK=from_bt(rockPose.invXform(reversed ? pB : pB+gap*n));
                contact.gap=static_cast<Real>(gap);
                for (const auto& existing : ws.contacts) {
                    if (existing.objectIndex==id && (existing.pointK-contact.pointK).squaredNorm()<Real(1e-20)) return;
                }
                ws.contacts.push_back(contact);
            }
        } collector(ws,rockPose,id,ignored);
        ws.scratch->clip1.resize(0); ws.scratch->clip2.resize(0);
        const auto& rockHull=*s.rockShapes[rockIndex]->getConvexPolyhedron();
        const auto& obstacleHull=*s.objectShapes[id]->getConvexPolyhedron();
        const auto normal=nearest.m_normalOnBInWorld.normalized();
        const auto rockAlignment=face_alignment(rockHull,rockPose,-normal);
        const auto obstacleAlignment=face_alignment(obstacleHull,obstaclePose,normal);
        // Clipping depths refer to A's face plane, not an arbitrary GJK axis.
        // Select a face aligned with that axis; genuine edge/edge contacts use
        // GJK's paired witnesses instead of inventing a face lever arm.
        constexpr btScalar aligned=btScalar(1)-btScalar(1e-6);
        if (rockAlignment>=aligned && rockAlignment>=obstacleAlignment) {
            btPolyhedralContactClipping::clipHullAgainstHull(normal,rockHull,obstacleHull,
                rockPose,obstaclePose,-BT_LARGE_FLOAT,btScalar(0),ws.scratch->clip1,ws.scratch->clip2,collector);
        } else if (obstacleAlignment>=aligned) {
            collector.reversed=true;
            btPolyhedralContactClipping::clipHullAgainstHull(-normal,obstacleHull,rockHull,
                obstaclePose,rockPose,-BT_LARGE_FLOAT,btScalar(0),ws.scratch->clip1,ws.scratch->clip2,collector);
        }
        if (collector.count==0) {
            collector.reversed=false;
            collector.addContactPoint(normal,nearest.m_pointInWorld,nearest.m_distance);
        }
        ws.hits.push_back({id,begin,ignored?collector.count:ws.contacts.size()-begin,ignored});
        for (std::size_t j=begin; j<ws.contacts.size(); ++j) {
            auto& contact=ws.contacts[j];
            std::size_t match=ws.previous.size();
            Real distance2=matchTolerance*matchTolerance;
            for (std::size_t k=0;k<ws.previous.size();++k) {
                const auto& old=ws.previous[k];
                const Real d=(old.pointK-contact.pointK).squaredNorm();
                if (!ws.matched[k] && old.objectIndex==id && old.normal.dot(contact.normal)>Real(0.9) && d<distance2) {
                    match=k; distance2=d;
                }
            }
            Vec3 tangent=Vec3::Zero();
            if (match<ws.previous.size()) {
                ws.matched[match]=1;
                tangent=ws.previous[match].tangent1;
                tangent-=contact.normal*contact.normal.dot(tangent);
                contact.impulseWorld=ws.previous[match].impulseWorld;
            }
            if (tangent.squaredNorm()<Real(1e-12)) {
                Eigen::Index axis=0; contact.normal.cwiseAbs().minCoeff(&axis);
                tangent=Vec3::Unit(axis); tangent-=contact.normal*contact.normal.dot(tangent);
            }
            contact.tangent1=tangent.normalized();
            contact.tangent2=contact.normal.cross(contact.tangent1);
        }
    }
#else
    (void)rotation; (void)position; (void)energy;
    throw std::runtime_error("this executable was built without obstacle support");
#endif
}

void ObstacleScene::writeScene(const std::filesystem::path& outputDirectory,const std::string& crs) const
{
    if (empty()) return;
    std::filesystem::create_directories(outputDirectory / "scene");
    std::ofstream out(outputDirectory / "obstacle_scene.csv");
    if (!out) throw std::runtime_error("cannot write obstacle_scene.csv");
    out<<std::setprecision(17)<<"object_index,kind,source_file,source_row,x,y,z,qw,qx,qy,qz,height,diameter_base,diameter_top,mu,energy_threshold,restitution,tree_sides,geometry_file\n";
    for (std::size_t i=0;i<size();++i) {
        const auto& d=object(i);
        std::string geometry;
        if (d.kind==ObstacleDefinition::Kind::Custom) {
            geometry="scene/obstacle_"+std::to_string(i+1)+".pts";
            std::ofstream pts(outputDirectory / geometry);
            pts<<std::setprecision(17);
            for (Eigen::Index v=0;v<d.verticesK.cols();++v) pts<<d.verticesK(0,v)<<' '<<d.verticesK(1,v)<<' '<<d.verticesK(2,v)<<'\n';
            if (!pts) throw std::runtime_error("cannot write obstacle scene geometry");
        }
        out<<i+1<<','<<(d.kind==ObstacleDefinition::Kind::Tree?"tree":"custom")<<','<<csv(d.sourcePath.generic_string())<<','<<d.sourceRow<<','
            <<d.origin.x()<<','<<d.origin.y()<<','<<d.origin.z()<<','<<d.orientation.w()<<','<<d.orientation.x()<<','<<d.orientation.y()<<','<<d.orientation.z()<<','
            <<d.height<<','<<d.diameterBase<<','<<d.diameterTop<<','<<d.material.mu<<','<<d.material.energyThreshold<<','<<d.material.restitution<<','
            <<(d.kind==ObstacleDefinition::Kind::Tree?impl_->sides:0)<<','<<csv(geometry)<<'\n';
    }
    if (!out) throw std::runtime_error("cannot finish obstacle_scene.csv");
    std::ofstream projection(outputDirectory / "scene" / "crs.prj"); projection<<crs;
    if (!projection) throw std::runtime_error("cannot write obstacle scene CRS");
}

void write_obstacle_contact_header(std::ostream& out)
{
    out<<"run_index,object_index,time,contact_count,ignored,impulse_x,impulse_y,impulse_z,moment_impulse_x,moment_impulse_y,moment_impulse_z\n";
}
void write_obstacle_contacts(std::ostream& out,std::size_t runIndex,Real time,
    const Mat3& rotation,const ObstacleQueryWorkspace& ws)
{
    out<<std::setprecision(17);
    for (const auto& hit:ws.hits) {
        Vec3 impulse=Vec3::Zero(),moment=Vec3::Zero();
        if (!hit.ignored) for (std::size_t j=hit.contactBegin;j<hit.contactBegin+hit.contactCount;++j) {
            const auto& c=ws.contacts[j]; impulse+=c.impulseWorld;
            moment+=(rotation*c.pointK).cross(c.impulseWorld);
        }
        out<<runIndex+1<<','<<hit.objectIndex+1<<','<<time<<','<<hit.contactCount<<','<<hit.ignored<<','
            <<impulse.x()<<','<<impulse.y()<<','<<impulse.z()<<','<<moment.x()<<','<<moment.y()<<','<<moment.z()<<'\n';
    }
    if (!out) throw std::runtime_error("cannot write obstacle contact log");
}
