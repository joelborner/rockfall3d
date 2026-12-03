#include "time_stepper.hpp"
#include <chrono>
#include <future>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
void check(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
MatX cube(Real half=Real(0.5))
{
    MatX points(3,8); Eigen::Index j=0;
    for(Real x:{-half,half}) for(Real y:{-half,half}) for(Real z:{-half,half}) points.col(j++)=Vec3(x,y,z);
    return points;
}
Terrain terrain()
{
    Terrain t; t.xll=0; t.yll=0; t.cell=1; t.invCell=1; t.nx=31; t.ny=31; t.xmax=30; t.ymax=30;
    t.z=MatX::Zero(31,31); t.gradx=MatX::Zero(31,31); t.grady=MatX::Zero(31,31); return t;
}
Rock rock(const Vec3& position,const Vec6& velocity=Vec6::Zero())
{
    Eigen::Matrix<Real,7,1> q; q<<position,1,0,0,0;
    return Rock(cube(),Real(2500),velocity,q);
}
ObstacleDefinition slab(const Vec3& offset=Vec3::Zero())
{
    ObstacleDefinition d; d.kind=ObstacleDefinition::Kind::Custom; d.verticesK=cube(1);
    d.origin=Vec3(10,10,5)+offset; d.material.mu=0; d.material.restitution=Real(0.5); return d;
}
}

int main()
{
    try {
        Terrain dem=terrain(); ObstacleInputConfig settings;
        const Rock r=rock(Vec3(10,10,Real(6.49)));
        ObstacleScene scene({slab()},{r.verticesK()},settings);
        ObstacleQueryWorkspace query;
        scene.query(0,Mat3::Identity(),r.q0().head<3>(),0,query);
        check(query.contacts.size()>=4,"face contact must generate multiple points");
        for(const auto& c:query.contacts) {
            check(c.normal.z()>Real(0.999),"slab normal points outward toward the rock");
            check(std::abs(c.pointK.z()+Real(0.5))<Real(1e-6),"contact must use rock-side witness");
            check(c.gap<=0,"active contact gap");
        }
        MatX octagon(3,16);
        for(int i=0;i<8;++i) for(int j=0;j<2;++j) {
            const Real a=Real(i)*Real(0.7853981633974483);
            octagon.col(2*i+j)=Vec3(Real(0.7)*std::cos(a),Real(0.7)*std::sin(a),j?Real(0.5):Real(-0.5));
        }
        ObstacleScene widePatch({slab()},{octagon},settings);
        widePatch.query(0,Mat3::Identity(),Vec3(10,10,Real(6.49)),0,query);
        check(query.contacts.size()>=8,"adapter must not reduce an octagonal patch to four points");

        const Vec3 shift(2784000,1196000,0);
        ObstacleScene rebased({slab(shift)},{r.verticesK()},settings);
        rebased.query(0,Mat3::Identity(),r.q0().head<3>()+shift,0,query);
        check(query.contacts.size()>=4 && query.contacts.front().normal.z()>Real(0.999),"large-coordinate collision");

        for(Real angle:{Real(0.2),Real(0.6),Real(0.9)}) {
            const Mat3 rotation=(Eigen::AngleAxis<Real>(angle,Vec3::UnitX())
                *Eigen::AngleAxis<Real>(angle*Real(0.7),Vec3::UnitY())).toRotationMatrix();
            for(Real x:{Real(10),Real(11.2)}) {
                scene.query(0,rotation,Vec3(x,10,Real(6.2)),0,query);
                check(!query.contacts.empty(),"inclined rock contact must be detected");
                for(const auto& c:query.contacts) {
                    const Real extent=c.pointK.cwiseAbs().maxCoeff();
                    check(std::abs(extent-Real(0.5))<Real(1e-5),
                        "oblique face/edge witness must lie on rock hull, not inside or outside it");
                }
            }
        }

        ObstacleDefinition tree=slab(); tree.kind=ObstacleDefinition::Kind::Tree;
        tree.origin=Vec3(10,10,0); tree.verticesK.resize(3,32);
        for(int i=0;i<16;++i) for(int j=0;j<2;++j) {
            const Real a=Real(i)*Real(0.39269908169872415);
            tree.verticesK.col(2*i+j)=Vec3(Real(0.1)*std::cos(a),Real(0.1)*std::sin(a),Real(j*8));
        }
        const Rock large=Rock(cube(1),2500,Vec6::Zero(),(Eigen::Matrix<Real,7,1>()<<10,10,4,1,0,0,0).finished());
        ObstacleScene forest({tree},{large.verticesK()},settings);
        forest.query(0,Mat3::Identity(),Vec3(10,10,4),0,query);
        check(!query.contacts.empty(),"thin trunk intersecting face interior must be detected");
        const auto before=query.narrowphaseQueries;
        forest.query(0,Mat3::Identity(),Vec3(9999,9999,4),0,query);
        check(query.contacts.empty() && query.narrowphaseQueries==before,"grid rejects distant trees");

        for(auto solver:{ContactSolverType::SorProx,ContactSolverType::JorProx})
        for(auto integrator:{RotationalIntegratorType::Schweizer,RotationalIntegratorType::Capobianco}) {
            TimeStepper step; step.solverType=solver; step.integrator.type=integrator; step.alpha=Real(0.5);
            step.atol=Real(1e-10); step.rtol=Real(1e-9); step.obstacles=&scene;
            TimeStepperStopCriteria stop; stop.maxTime=Real(0.002); stop.maxSteps=1; stop.settleMinSteps=100;
            Vec6 incoming=Vec6::Zero(); incoming(2)=-2;
            const Rock moving=rock(Vec3(10,10,Real(6.49)),incoming);
            const auto result=step.run(dem,moving,Real(0.002),stop);
            check(result.stopReason==TimeStepperStopReason::MaxSteps,"obstacle solve converges");
            check(std::abs(result.u.back()(2)-Real(1))<Real(1e-5),"normal restitution uses obstacle coefficient");
            auto frictionSlab=slab(); frictionSlab.material.mu=1;
            ObstacleScene frictionScene({frictionSlab},{moving.verticesK()},settings);
            step.obstacles=&frictionScene; incoming(0)=1;
            const auto sliding=step.run(dem,rock(Vec3(10,10,Real(6.49)),incoming),Real(0.002),stop);
            check(sliding.stopReason==TimeStepperStopReason::MaxSteps,"frictional obstacle solve converges");
            check(std::abs(sliding.u.back()(0))<Real(1e-5),"obstacle tangential restitution stays zero");

            auto ignored=slab(); ignored.material.energyThreshold=1;
            ObstacleScene transparent({ignored},{moving.verticesK()},settings);
            step.obstacles=&transparent;
            const auto through=step.run(dem,moving,Real(0.002),stop);
            check(through.u.back()(2)<-2,"energy cutoff bypasses contact without changing scene geometry");

            ObstacleDefinition wall=slab(); wall.origin=Vec3(Real(11.49),10,1); wall.material.mu=Real(0.4);
            ObstacleScene mixed({wall},{moving.verticesK()},settings); step.obstacles=&mixed;
            incoming.setZero(); incoming(0)=2; incoming(2)=-1;
            step.terrainInteractions.rollingFrictionCoefficient=Real(0.02);
            // Eight simultaneous contacts increase the Jacobi spectral radius;
            // use a smaller relaxation, not a change to the contact laws.
            step.alpha=solver==ContactSolverType::JorProx ? Real(0.2) : Real(0.5);
            const auto simultaneous=step.run(dem,rock(Vec3(10,10,Real(0.49)),incoming),Real(0.002),stop);
            if(simultaneous.stopReason!=TimeStepperStopReason::MaxSteps)
                std::cerr<<"mixed solve: solver="<<static_cast<int>(solver)<<" integrator="<<static_cast<int>(integrator)
                    <<" stop="<<stop_reason_name(simultaneous.stopReason)<<'\n';
            check(simultaneous.stopReason==TimeStepperStopReason::MaxSteps,"coupled terrain/obstacle rolling contact converges");
            check(simultaneous.u.back().allFinite(),"mixed contact velocity is finite");
        }

        TimeStepper plain; TimeStepperStopCriteria stop; stop.maxTime=Real(0.1);
        const auto baseline=plain.run(dem,r,Real(0.002),stop);
        ObstacleScene empty({}, {},settings); plain.obstacles=&empty;
        const auto unchanged=plain.run(dem,r,Real(0.002),stop);
        check(baseline.q.size()==unchanged.q.size(),"empty obstacle scene preserves number of steps");
        for(std::size_t i=0;i<baseline.q.size();++i)
            check((baseline.q[i].array()==unchanged.q[i].array()).all()
                && (baseline.u[i].array()==unchanged.u[i].array()).all(),"empty scene preserves exact trajectory states");

        auto independentRun=[&]() {
            TimeStepper step; step.solverType=ContactSolverType::SorProx; step.obstacles=&scene;
            TimeStepperWorkspace scratch;
            TimeStepperStopCriteria one; one.maxTime=Real(0.002); one.maxSteps=1;
            Vec6 velocity=Vec6::Zero(); velocity(2)=-2;
            const Rock moving=rock(Vec3(10,10,Real(6.49)),velocity);
            const auto first=step.run(dem,moving,Real(0.002),scratch,one);
            const auto second=step.run(dem,moving,Real(0.002),scratch,one);
            check((first.u.back().array()==second.u.back().array()).all(),"contact cache must reset between trajectories");
            return second;
        };
        auto worker1=std::async(std::launch::async,independentRun);
        auto worker2=std::async(std::launch::async,independentRun);
        const auto one=worker1.get(),two=worker2.get();
        check(one.stopReason==TimeStepperStopReason::MaxSteps && two.stopReason==one.stopReason
            && (one.u.back().array()==two.u.back().array()).all(),"shared scene must preserve independent worker results");
        std::cout<<"Obstacle geometry, frames, restitution, coupled solves and empty scene checks passed\n";
        return 0;
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
