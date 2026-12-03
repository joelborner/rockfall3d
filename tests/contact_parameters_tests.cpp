#include "contact_parameters.hpp"
#include "sor_solver.hpp"

#include <array>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {

using Materials = std::array<ContactCoefficients, 2>;

bool workspace_capacity_survives_active_resize()
{
    ContactSolverWorkspace ws;
    ws.ensureContactCapacity(8);
    ws.ensureRollingCapacity(8);
    // Terrain assembly sizes W to its active contacts, not its scratch capacity.
    ws.WN.resize(6, 1); ws.WT1.resize(6, 1); ws.WT2.resize(6, 1);
    ws.WR1.resize(6, 1); ws.WR2.resize(6, 1);
    // A small mixed patch must not shrink scratch needed by the next terrain step.
    ws.ensureContactCapacity(2);
    ws.ensureRollingCapacity(2);
    if (ws.MWN.cols() < 8 || ws.MWT1.cols() < 8 || ws.MWT2.cols() < 8
        || ws.MWR1.cols() < 8 || ws.MWR2.cols() < 8) {
        std::cerr << "Mixed contacts shrank terrain solver scratch buffers\n";
        return false;
    }
    ws.ensureContactCapacity(12);
    ws.ensureRollingCapacity(12);
    return ws.MWN.cols() >= 12 && ws.MWT1.cols() >= 12 && ws.MWT2.cols() >= 12
        && ws.MWR1.cols() >= 12 && ws.MWR2.cols() >= 12;
}

bool close(Real actual, Real expected, Real tolerance = Real(1e-8))
{
    return std::abs(actual - expected)
        <= tolerance * std::max(Real(1), std::abs(expected));
}

bool close(const Vec6& actual, const Vec6& expected)
{
    return (actual - expected).norm() <= Real(1e-8) * std::max(Real(1), expected.norm());
}

template <bool Rolling>
void initialize(ContactSolverWorkspace& ws)
{
    // Two independent normals; rolling at either contact shares the other
    // contact's tangent plane. Inactive capacity must never be assembled.
    ws.ensureContactCapacity(3);
    ws.WN.setZero(); ws.WT1.setZero(); ws.WT2.setZero();
    ws.WN(2, 0) = 1; ws.WT1(0, 0) = 1; ws.WT2(1, 0) = 1;
    ws.WN(5, 1) = 1; ws.WT1(3, 1) = 1; ws.WT2(4, 1) = 1;
    ws.PNsub.setZero(); ws.PTsub.setZero();
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    ws.WN.col(2).setConstant(nan);
    ws.WT1.col(2).setConstant(nan);
    ws.WT2.col(2).setConstant(nan);
    ws.PNsub(2) = nan; ws.PTsub.row(2).setConstant(nan);
    ws.gammaNA.setConstant(nan);
    ws.gammaT1A.setConstant(nan);
    ws.gammaT2A.setConstant(nan);
    if constexpr (Rolling) {
        ws.ensureRollingCapacity(3);
        ws.WR1.setZero(); ws.WR2.setZero(); ws.PRsub.setZero();
        ws.WR1(3, 0) = 1; ws.WR2(4, 0) = 1;
        ws.WR1(0, 1) = 1; ws.WR2(1, 1) = 1;
        ws.WR1.col(2).setConstant(nan);
        ws.WR2.col(2).setConstant(nan);
        ws.PRsub.row(2).setConstant(nan);
    }
}

template <bool Sor, bool Rolling, bool PerContact>
auto solve(ContactSolverWorkspace& ws, std::size_t n,
    const Vec6& free, const Vec6& before, const ContactCoefficients& scalar,
    const ContactCoefficients* coefficients = nullptr, std::uint32_t maxiter = 10000)
{
    if constexpr (Sor) {
        return sor_project<Rolling, PerContact>(ws, n, Mat6::Identity(), free, before,
            scalar.mu, scalar.muR, Real(0.2), scalar.epsilonN, scalar.epsilonT,
            Real(1e-12), Real(1e-10), maxiter, coefficients);
    }
    else {
        return jor_project<Rolling, PerContact>(ws, n, Mat6::Identity(), free, before,
            scalar.mu, scalar.muR, Real(0.2), scalar.epsilonN, scalar.epsilonT,
            Real(1e-12), Real(1e-10), maxiter, coefficients);
    }
}

template <bool Rolling>
bool admissible(const ContactSolverWorkspace& ws, const Materials& materials)
{
    for (Eigen::Index j = 0; j < 2; ++j) {
        const auto& c = materials[static_cast<std::size_t>(j)];
        if (!std::isfinite(ws.PNsub(j)) || ws.PNsub(j) < Real(0)
            || !ws.PTsub.row(j).allFinite()
            || std::hypot(ws.PTsub(j, 0), ws.PTsub(j, 1))
                > c.mu * ws.PNsub(j) + Real(1e-8)) return false;
        if constexpr (Rolling) {
            if (!ws.PRsub.row(j).allFinite()
                || std::hypot(ws.PRsub(j, 0), ws.PRsub(j, 1))
                    > c.muR * ws.PNsub(j) + Real(1e-8)) return false;
            if (c.muR == Real(0)
                && (ws.PRsub(j, 0) != Real(0) || ws.PRsub(j, 1) != Real(0))) return false;
        }
    }
    if constexpr (!Rolling) {
        if (ws.WR1.size() || ws.WR2.size() || ws.MWR1.size() || ws.MWR2.size()
            || ws.PRsub.size() || ws.rollingStep.size()) return false;
    }
    return true;
}

template <bool Rolling>
bool identical_impulses(const ContactSolverWorkspace& a, const ContactSolverWorkspace& b)
{
    if (!(a.PNsub.head(2) == b.PNsub.head(2)).all()
        || !(a.PTsub.topRows(2).array() == b.PTsub.topRows(2).array()).all()) return false;
    if constexpr (Rolling) {
        if (!(a.PRsub.topRows(2).array() == b.PRsub.topRows(2).array()).all()) return false;
    }
    return true;
}

template <bool Rolling>
Vec6 reconstructed(const ContactSolverWorkspace& ws, const Vec6& free)
{
    Vec6 velocity = free + ws.MWN.leftCols(2) * ws.PNsub.head(2).matrix()
        + ws.MWT1.leftCols(2) * ws.PTsub.topRows(2).col(0)
        + ws.MWT2.leftCols(2) * ws.PTsub.topRows(2).col(1);
    if constexpr (Rolling) {
        velocity += ws.MWR1.leftCols(2) * ws.PRsub.topRows(2).col(0)
            + ws.MWR2.leftCols(2) * ws.PRsub.topRows(2).col(1);
    }
    return velocity;
}

template <bool Sor, bool Rolling>
bool uniform_matches_scalars()
{
    Vec6 free; free << 3, 4, -1, 4, 3, -2;
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    const Materials ignored{{ {nan, nan, nan, nan}, {nan, nan, nan, nan} }};
    for (Real mu : { Real(0), Real(0.5) }) {
        for (Real muR : { Real(0), Real(0.25) }) {
            for (Real en : { Real(0), Real(0.2) }) {
                for (Real et : { Real(0), Real(0.3) }) {
                    const ContactCoefficients scalar{mu, muR, en, et};
                    const Materials materials{{ scalar, scalar }};
                    ContactSolverWorkspace a, b, c;
                    initialize<Rolling>(a);
                    a.PNsub(0) = Real(0.1); a.PNsub(1) = Real(0.2);
                    a.PTsub.topRows(2).setConstant(Real(0.03));
                    if constexpr (Rolling) a.PRsub.topRows(2).setConstant(Real(0.02));
                    b = a; c = a;
                    const auto legacy = solve<Sor, Rolling, false>(a, 2, free, free, scalar);
                    // Deliberately different scalars must be ignored in array mode.
                    const auto array = solve<Sor, Rolling, true>(b, 2, free, free,
                        ContactCoefficients{}, materials.data());
                    const auto constant = solve<Sor, Rolling, false>(c, 2, free, free,
                        scalar, ignored.data());
                    if (!legacy.converged || !array.converged || !constant.converged
                        || !(legacy.velocity.array() == array.velocity.array()).all()
                        || !(legacy.velocity.array() == constant.velocity.array()).all()
                        || !identical_impulses<Rolling>(a, b)
                        || !identical_impulses<Rolling>(a, c)
                        || !admissible<Rolling>(a, materials)
                        || !admissible<Rolling>(b, materials)) return false;
                }
            }
        }
    }
    return true;
}

template <bool Sor, bool Rolling>
bool obstacle_normal_restitution()
{
    ContactSolverWorkspace ws;
    initialize<Rolling>(ws);
    // Only the second contact has restitution. Its muR=0 must not disable
    // rolling at the first contact or inherit that contact's rolling cone.
    const Materials materials{{ {Real(0.5), Real(0.25), 0, 0},
        {Real(0.2), 0, Real(0.5), 0} }};
    Vec6 free; free << 3, 4, -1, 4, 3, -2;
    const auto result = solve<Sor, Rolling, true>(ws, 2, free, free,
        ContactCoefficients{}, materials.data());
    const Real tangentReduction = Real(0.6) + (Rolling ? Real(0.25) : Real(0));
    Vec6 expected;
    expected << Real(2.7), Real(3.6), 0,
        Real(4) * (Real(1) - tangentReduction / Real(5)),
        Real(3) * (Real(1) - tangentReduction / Real(5)), 1;
    if (!result.converged || !close(result.velocity, expected)
        || !close(result.velocity, reconstructed<Rolling>(ws, free))
        || !close(ws.PNsub(0), 1) || !close(ws.PNsub(1), 3)
        || !close(ws.PTsub(0, 0), Real(-0.3))
        || !close(ws.PTsub(0, 1), Real(-0.4))
        || !close(ws.PTsub(1, 0), Real(-0.48))
        || !close(ws.PTsub(1, 1), Real(-0.36))
        || !admissible<Rolling>(ws, materials)) return false;
    if constexpr (Rolling) {
        if (!close(ws.PRsub(0, 0), Real(-0.2))
            || !close(ws.PRsub(0, 1), Real(-0.15))) return false;
    }
    return true;
}

template <bool Sor, bool Rolling>
bool mixed_tangent_restitution()
{
    ContactSolverWorkspace ws;
    initialize<Rolling>(ws);
    const Materials materials{{ {Real(0.5), Real(0.25), 0, Real(0.5)},
        {Real(0.2), 0, Real(0.5), 0} }};
    Vec6 free; free << Real(0.2), Real(-0.1), -1, 3, 4, -2;
    // A nonparallel pre-impact obstacle tangent detects accidental use of
    // terrain epsilonT there; the terrain sticks at -epsilonT * gammaTA.
    Vec6 before; before << Real(0.2), Real(-0.1), -1, -2, 1, -2;
    const ContactCoefficients misleading{Real(0.9), Real(0.8), Real(0.7), Real(0.6)};
    const auto result = solve<Sor, Rolling, true>(ws, 2, free, before,
        misleading, materials.data());
    const Real tangentReduction = Real(0.6) + (Rolling ? Real(0.25) : Real(0));
    Vec6 expected;
    expected << Real(-0.1), Real(0.05), 0,
        Real(3) * (Real(1) - tangentReduction / Real(5)),
        Real(4) * (Real(1) - tangentReduction / Real(5)), 1;
    return result.converged && close(result.velocity, expected)
        && close(result.velocity, reconstructed<Rolling>(ws, free))
        && close(ws.PNsub(0), 1) && close(ws.PNsub(1), 3)
        && close(ws.PTsub(0, 0), Real(-0.3))
        && close(ws.PTsub(0, 1), Real(0.15))
        && close(ws.PTsub(1, 0), Real(-0.36))
        && close(ws.PTsub(1, 1), Real(-0.48))
        && admissible<Rolling>(ws, materials);
}

template <bool Sor, bool Rolling>
bool zero_restitution_skips_preimpact()
{
    ContactSolverWorkspace ws;
    initialize<Rolling>(ws);
    const Materials materials{{ {Real(0.5), Real(0.25), 0, 0}, {Real(0.2), 0, 0, 0} }};
    Vec6 free; free << 3, 4, -1, 4, 3, -2;
    const Vec6 before = Vec6::Constant(std::numeric_limits<Real>::quiet_NaN());
    const ContactCoefficients misleading{0, 0, Real(0.8), Real(0.9)};
    const auto result = solve<Sor, Rolling, true>(ws, 2, free, before,
        misleading, materials.data());
    const Real tangentReduction = Real(0.4) + (Rolling ? Real(0.25) : Real(0));
    Vec6 expected;
    expected << Real(2.7), Real(3.6), 0,
        Real(4) * (Real(1) - tangentReduction / Real(5)),
        Real(3) * (Real(1) - tangentReduction / Real(5)), 0;
    if (!result.converged || !close(result.velocity, expected)
        || !admissible<Rolling>(ws, materials)) return false;
    for (Eigen::Index j = 0; j < 2; ++j) {
        if (!std::isnan(ws.gammaNA(j)) || !std::isnan(ws.gammaT1A(j))
            || !std::isnan(ws.gammaT2A(j))) return false;
    }
    return true;
}

template <bool Sor, bool Rolling>
bool empty_and_null_inputs()
{
    const ContactCoefficients defaults;
    if (defaults.mu != 0 || defaults.muR != 0
        || defaults.epsilonN != 0 || defaults.epsilonT != 0) return false;
    ContactSolverWorkspace ws;
    const Vec6 free = Vec6::Ones();
    const auto result = solve<Sor, Rolling, true>(ws, 0, free, free, defaults, &defaults);
    if (!result.converged || !close(result.velocity, free) || ws.WN.size()) return false;
    for (std::size_t count : {std::size_t(0), std::size_t(2)}) {
        bool rejected = false;
        try {
            (void)solve<Sor, Rolling, true>(ws, count, free, free, defaults);
        }
        catch (const std::invalid_argument&) {
            rejected = true;
        }
        if (!rejected || ws.WN.size()) return false;
    }
    return true;
}

template <bool Sor, bool Rolling>
bool iteration_limit_velocity()
{
    const Materials materials{{ {Real(0.5), Real(0.25), 0, 0},
        {Real(0.2), 0, Real(0.5), 0} }};
    Vec6 free; free << 3, 4, -1, 4, 3, -2;
    for (std::uint32_t maxiter : {0u, 1u}) {
        ContactSolverWorkspace ws;
        initialize<Rolling>(ws);
        ws.PNsub(0) = Real(0.1); ws.PNsub(1) = Real(0.2);
        const auto result = solve<Sor, Rolling, true>(ws, 2, free, free,
            ContactCoefficients{}, materials.data(), maxiter);
        if (result.converged || !close(result.velocity, reconstructed<Rolling>(ws, free)))
            return false;
    }
    return true;
}

template <bool Sor, bool Rolling>
bool run_tests()
{
    const auto check = [](bool passed, const char* name) {
        if (!passed) std::cerr << (Sor ? "SOR " : "JOR ")
            << (Rolling ? "rolling: " : "Coulomb: ") << name << '\n';
        return passed;
    };
    return check(uniform_matches_scalars<Sor, Rolling>(), "uniform coefficients")
        && check(obstacle_normal_restitution<Sor, Rolling>(), "obstacle normal restitution")
        && check(mixed_tangent_restitution<Sor, Rolling>(), "mixed tangent restitution")
        && check(zero_restitution_skips_preimpact<Sor, Rolling>(), "zero restitution fast path")
        && check(empty_and_null_inputs<Sor, Rolling>(), "empty/null inputs")
        && check(iteration_limit_velocity<Sor, Rolling>(), "iteration-limit velocity");
}

} // namespace

int main()
{
    return workspace_capacity_survives_active_resize()
        && run_tests<false, false>() && run_tests<false, true>()
        && run_tests<true, false>() && run_tests<true, true>() ? 0 : 1;
}
