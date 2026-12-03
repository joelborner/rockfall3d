#pragma once
#include "obstacle_collision.hpp"
#include "sor_solver.hpp"

// Assembly for mixed contacts only. The original terrain-only assembly and
// scalar-coefficient solver specializations remain the ordinary hot path.
inline void set_contact_column(ContactSolverWorkspace& ws, Eigen::Index j,
    const Mat3& rotation, const Vec3& pointK, const Vec3& n, const Vec3& t1, const Vec3& t2)
{
    ws.WN.col(j).head<3>()=n;
    ws.WN.col(j).tail<3>()=pointK.cross(rotation.transpose()*n);
    ws.WT1.col(j).head<3>()=t1;
    ws.WT1.col(j).tail<3>()=pointK.cross(rotation.transpose()*t1);
    ws.WT2.col(j).head<3>()=t2;
    ws.WT2.col(j).tail<3>()=pointK.cross(rotation.transpose()*t2);
}

struct MixedContactResult { Vec6 velocity=Vec6::Zero(); bool converged{}, activeTerrain{}; };

template<bool RollingEnabled>
MixedContactResult solve_mixed_contacts(const ObstacleScene& scene, const Rock& rock,
    const Mat3& rotation, std::size_t nTerrain, const TerrainQueryWorkspace& terrain,
    ObstacleQueryWorkspace& obstacles, ContactSolverWorkspace& ws,
    std::vector<ContactCoefficients>& coefficients, ArrX& terrainPN, MatX& terrainPT, MatX& terrainPR,
    const Mat6& mobility, const Vec6& freeVelocity, const Vec6& incomingVelocity,
    Real mu, Real muR, Real epsilonN, Real epsilonT, bool useSor,
    Real alpha, Real atol, Real rtol, std::uint32_t maxiter)
{
    const std::size_t count=nTerrain+obstacles.contacts.size();
    ws.ensureContactCapacity(count);
    if constexpr(RollingEnabled) ws.ensureRollingCapacity(count);
    coefficients.resize(count);
    for (std::size_t j=0;j<nTerrain;++j) {
        const auto v=terrain.contactIdx(static_cast<Eigen::Index>(j));
        const Real gx=terrain.dhdx(static_cast<Eigen::Index>(j)),gy=terrain.dhdy(static_cast<Eigen::Index>(j));
        const Vec3 n=Vec3(-gx,-gy,1).normalized(), t1=Vec3(1,0,gx).normalized(), t2=n.cross(t1);
        set_contact_column(ws,static_cast<Eigen::Index>(j),rotation,rock.verticesK().col(v),n,t1,t2);
        coefficients[j]={mu,muR,epsilonN,epsilonT};
        ws.PNsub(j)=terrainPN(v); ws.PTsub.row(j)=terrainPT.row(v);
        if constexpr(RollingEnabled) {
            ws.WR1.col(j).head<3>().setZero(); ws.WR2.col(j).head<3>().setZero();
            ws.WR1.col(j).tail<3>()=rotation.transpose()*t1;
            ws.WR2.col(j).tail<3>()=rotation.transpose()*t2;
            ws.PRsub.row(j)=terrainPR.row(v);
        }
    }
    for (std::size_t k=0;k<obstacles.contacts.size();++k) {
        auto& c=obstacles.contacts[k]; const std::size_t j=nTerrain+k;
        const auto& material=scene.object(c.objectIndex).material;
        set_contact_column(ws,static_cast<Eigen::Index>(j),rotation,c.pointK,c.normal,c.tangent1,c.tangent2);
        coefficients[j]={material.mu,Real(0),material.restitution,Real(0)};
        const Real pn=std::max(Real(0),c.impulseWorld.dot(c.normal));
        Eigen::Matrix<Real,2,1> pt(c.impulseWorld.dot(c.tangent1),c.impulseWorld.dot(c.tangent2));
        const Real length=pt.norm();
        if (length>material.mu*pn && length>Real(0)) pt*=material.mu*pn/length;
        ws.PNsub(j)=pn; ws.PTsub.row(j)=pt.transpose();
        if constexpr(RollingEnabled) {
            // muR=0 fixes obstacle moment impulses to zero. Their unconstrained
            // angular velocities do not enter the contact response.
            ws.WR1.col(j).setZero(); ws.WR2.col(j).setZero(); ws.PRsub.row(j).setZero();
        }
    }
    MixedContactResult result;
    if (useSor) {
        const auto solve=sor_project<RollingEnabled,true>(ws,count,mobility,freeVelocity,incomingVelocity,
            mu,muR,alpha,epsilonN,epsilonT,atol,rtol,maxiter,coefficients.data());
        result.velocity=solve.velocity; result.converged=solve.converged;
    } else {
        const auto solve=jor_project<RollingEnabled,true>(ws,count,mobility,freeVelocity,incomingVelocity,
            mu,muR,alpha,epsilonN,epsilonT,atol,rtol,maxiter,coefficients.data());
        result.velocity=solve.velocity; result.converged=solve.converged;
    }
    if (!result.converged) return result;
    for (std::size_t j=0;j<nTerrain;++j) {
        const auto v=terrain.contactIdx(static_cast<Eigen::Index>(j));
        terrainPN(v)=ws.PNsub(j); terrainPT.row(v)=ws.PTsub.row(j);
        if constexpr(RollingEnabled) terrainPR.row(v)=ws.PRsub.row(j);
        result.activeTerrain=result.activeTerrain || ws.PNsub(j)>Real(0);
    }
    for (std::size_t k=0;k<obstacles.contacts.size();++k) {
        auto& c=obstacles.contacts[k]; const std::size_t j=nTerrain+k;
        c.impulseWorld=c.normal*ws.PNsub(j)+c.tangent1*ws.PTsub(j,0)+c.tangent2*ws.PTsub(j,1);
    }
    return result;
}
