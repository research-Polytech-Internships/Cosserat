/******************************************************************************
 * Unit tests for SE3::computeAd — verrouille le bugfix 2026-06-08.
 *
 * Convention: ξ ∈ se(3) ≅ ℝ⁶ avec
 *   ξ.head<3>() = ω  (angular)   ⟵ cohérent avec computeExp/computeLog
 *   ξ.tail<3>() = ρ  (linear)
 *
 * ad_ξ : se(3) → se(3) est l'opérateur Lie bracket [ξ, ·] :
 *   [ξ₁, ξ₂] = (ω₁ × ω₂ ; ω₁ × ρ₂ − ω₂ × ρ₁)
 *
 * Matrix form (convention [ω;ρ]) :
 *   ad_ξ = ( [ω]×    0   )
 *          ( [ρ]×   [ω]× )
 *
 * Ce fichier vérifie :
 *   1. Forme matricielle bloc explicite
 *   2. Auto-commutation : ad_ξ(ξ) = 0
 *   3. Antisymétrie : ad_ξ(η) + ad_η(ξ) = 0
 *   4. Crochet de Lie : ad_ξ η = (ω₁×ω₂ ; ω₁×ρ₂ − ω₂×ρ₁)
 *   5. Identité de Jacobi : [ξ,[η,ζ]] + [η,[ζ,ξ]] + [ζ,[ξ,η]] = 0
 *   6. Routing CRTP : LieGroupBase::ad(v) → SE3::computeAd via requires
 *   7. Cohérence avec computeAdjoint : limite linéaire Ad_{exp(εξ)} ≈ I + ε ad_ξ
 *
 * Author: cosserat-shell session (Younes Adagolodjo)
 ******************************************************************************/
#include <gtest/gtest.h>
#include <liegroups/SE3.h>

#include <Eigen/Dense>

using SE3d = sofa::component::cosserat::liegroups::SE3<double>;
using Mat6 = Eigen::Matrix<double, 6, 6>;
using Vec6 = Eigen::Matrix<double, 6, 1>;
using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;

namespace {

Mat3 skew(const Vec3& v) {
    Mat3 S;
    S <<  0.0, -v.z(),  v.y(),
         v.z(),   0.0, -v.x(),
        -v.y(),  v.x(),   0.0;
    return S;
}

Vec6 makeTwist(const Vec3& omega, const Vec3& rho) {
    Vec6 xi;
    xi.head<3>() = omega;
    xi.tail<3>() = rho;
    return xi;
}

}  // namespace

// ── 1. Matrix block structure ────────────────────────────────────────────────

TEST(SE3ComputeAd, MatrixBlockStructure) {
    const Vec3 omega(1.0, 2.0, 3.0);
    const Vec3 rho(4.0, 5.0, 6.0);
    const Vec6 xi = makeTwist(omega, rho);

    const Mat6 ad = SE3d::computeAd(xi);

    // Top-left: [ω]×
    EXPECT_TRUE(ad.block<3,3>(0,0).isApprox(skew(omega)))
        << "block(0,0) doit être [ω]×";
    // Bottom-right: [ω]×
    EXPECT_TRUE(ad.block<3,3>(3,3).isApprox(skew(omega)))
        << "block(3,3) doit être [ω]× (même que top-left)";
    // Bottom-left: [ρ]×
    EXPECT_TRUE(ad.block<3,3>(3,0).isApprox(skew(rho)))
        << "block(3,0) doit être [ρ]× (convention [ω;ρ])";
    // Top-right: 0
    EXPECT_TRUE(ad.block<3,3>(0,3).isZero())
        << "block(0,3) doit être 0 — sinon convention inverse [ρ;ω]";
}

// ── 2. Self-commutation ad_ξ(ξ) = 0 ──────────────────────────────────────────

TEST(SE3ComputeAd, SelfCommutationIsZero) {
    for (int trial = 0; trial < 10; ++trial) {
        const Vec6 xi = Vec6::Random();
        const Mat6 ad = SE3d::computeAd(xi);
        EXPECT_TRUE((ad * xi).isZero(1e-12))
            << "ad_ξ(ξ) ≠ 0 pour ξ = " << xi.transpose();
    }
}

// ── 3. Antisymmetry: ad_ξ η + ad_η ξ = 0 ─────────────────────────────────────

TEST(SE3ComputeAd, AntisymmetryOfBracket) {
    for (int trial = 0; trial < 10; ++trial) {
        const Vec6 xi  = Vec6::Random();
        const Vec6 eta = Vec6::Random();
        const Mat6 ad_xi  = SE3d::computeAd(xi);
        const Mat6 ad_eta = SE3d::computeAd(eta);
        EXPECT_TRUE((ad_xi * eta + ad_eta * xi).isZero(1e-12))
            << "ad_ξ η + ad_η ξ ≠ 0";
    }
}

// ── 4. Explicit Lie bracket form ─────────────────────────────────────────────

TEST(SE3ComputeAd, ExplicitBracketFormula) {
    // [ξ₁, ξ₂] = (ω₁ × ω₂ ; ω₁ × ρ₂ - ω₂ × ρ₁)
    const Vec3 om1(0.3, -0.7, 1.1);
    const Vec3 rh1(0.5,  0.2, -0.4);
    const Vec3 om2(-0.9, 0.4, 0.6);
    const Vec3 rh2(1.2, -0.3, 0.8);
    const Vec6 xi  = makeTwist(om1, rh1);
    const Vec6 eta = makeTwist(om2, rh2);

    const Vec6 bracket_expected =
        makeTwist(om1.cross(om2), om1.cross(rh2) - om2.cross(rh1));

    const Vec6 bracket_via_ad = SE3d::computeAd(xi) * eta;

    EXPECT_TRUE(bracket_via_ad.isApprox(bracket_expected, 1e-12))
        << "ad_ξ η ≠ crochet de Lie attendu";
}

// ── 5. Jacobi identity ────────────────────────────────────────────────────────

TEST(SE3ComputeAd, JacobiIdentity) {
    // [ξ, [η, ζ]] + [η, [ζ, ξ]] + [ζ, [ξ, η]] = 0
    for (int trial = 0; trial < 5; ++trial) {
        const Vec6 xi   = Vec6::Random();
        const Vec6 eta  = Vec6::Random();
        const Vec6 zeta = Vec6::Random();

        const Vec6 a = SE3d::computeAd(xi)   * (SE3d::computeAd(eta)  * zeta);
        const Vec6 b = SE3d::computeAd(eta)  * (SE3d::computeAd(zeta) * xi);
        const Vec6 c = SE3d::computeAd(zeta) * (SE3d::computeAd(xi)   * eta);

        EXPECT_TRUE((a + b + c).isZero(1e-11))
            << "Jacobi identity violated";
    }
}

// ── 6. CRTP routing: LieGroupBase::ad(v) → SE3::computeAd ─────────────────────

TEST(SE3ComputeAd, CRTPRoutingViaLieGroupBaseAd) {
    // Le call site `SE3d::ad(twist)` (static, via LieGroupBase::ad)
    // doit utiliser SE3::computeAd grâce au `requires` constexpr.
    const Vec3 omega(0.5, -0.3, 0.7);
    const Vec3 rho(1.0, 0.2, -0.5);
    const Vec6 xi = makeTwist(omega, rho);

    const Mat6 ad_via_static  = SE3d::ad(xi);          // LieGroupBase::ad → computeAd
    const Mat6 ad_via_direct  = SE3d::computeAd(xi);   // direct call

    EXPECT_TRUE(ad_via_static.isApprox(ad_via_direct, 1e-14))
        << "SE3d::ad(twist) doit router vers SE3::computeAd via CRTP requires";
}

// ── 7. Linearization of Ad_{exp(εξ)} ──────────────────────────────────────────

TEST(SE3ComputeAd, MatchesLinearizedGroupAdjoint) {
    // Ad_{exp(εξ)} ≈ I + ε · ad_ξ + O(ε²)
    // ⟹ (Ad_{exp(εξ)} - I) / ε → ad_ξ quand ε → 0
    const Vec3 omega(0.2, -0.1, 0.4);
    const Vec3 rho(0.3, 0.5, -0.2);
    const Vec6 xi = makeTwist(omega, rho);

    const double eps = 1e-5;
    const SE3d g_eps = SE3d::computeExp(eps * xi);
    const Mat6 Ad_g  = g_eps.adjoint();   // Ad_{exp(εξ)}

    const Mat6 ad_xi          = SE3d::computeAd(xi);
    const Mat6 ad_xi_via_diff = (Ad_g - Mat6::Identity()) / eps;

    // Tolérance large car FD ordre 1 sur ε=1e-5
    EXPECT_TRUE(ad_xi.isApprox(ad_xi_via_diff, 1e-4))
        << "(Ad_{exp(εξ)} - I)/ε ≉ ad_ξ — convention ou formule incohérente";
}

// ─────────────────────────────────────────────────────────────────────────────
//  Tests de computeSmallCoAd — ãd_γ (Eq. 9 de Javadi & Chhabra 2025)
//
//  Convention duale [m(head); n(tail)] cohérente avec [ω; ρ] des tangents.
//  Formule attendue : ãd_γ = ([m]× [n]× ; [n]× 0)
// ─────────────────────────────────────────────────────────────────────────────

// ── 8. Structure bloc de ãd_γ ────────────────────────────────────────────────

TEST(SE3SmallCoAd, MatrixBlockStructure) {
    const Vec3 m(1.0, 2.0, 3.0);
    const Vec3 n(4.0, 5.0, 6.0);
    const Vec6 gamma = makeTwist(m, n);   // [m(head); n(tail)]

    const Mat6 ad_tilde = SE3d::computeSmallCoAd(gamma);

    EXPECT_TRUE(ad_tilde.block<3,3>(0,0).isApprox(skew(m)))
        << "block(0,0) doit être [m]× (couple/angular dual)";
    EXPECT_TRUE(ad_tilde.block<3,3>(0,3).isApprox(skew(n)))
        << "block(0,3) doit être [n]× (force/linear dual)";
    EXPECT_TRUE(ad_tilde.block<3,3>(3,0).isApprox(skew(n)))
        << "block(3,0) doit être [n]× (symétrique au coin)";
    EXPECT_TRUE(ad_tilde.block<3,3>(3,3).isZero())
        << "block(3,3) doit être 0 (convention Eq. 9 papier)";
}

// ── 9. Dualité : ãd_γ ξ = ad_ξ^T γ ───────────────────────────────────────────

TEST(SE3SmallCoAd, DualityWithAd) {
    // C'est LA propriété qui définit ãd : pour tout ξ ∈ se(3), γ ∈ se(3)*,
    //     ãd_γ ξ = ad_ξ^T γ
    // Vu en Eq. 80 de l'Appendice B du papier.
    for (int trial = 0; trial < 10; ++trial) {
        const Vec6 xi    = Vec6::Random();
        const Vec6 gamma = Vec6::Random();

        const Vec6 via_smallCoAd = SE3d::computeSmallCoAd(gamma) * xi;
        const Vec6 via_adTrans   = SE3d::computeAd(xi).transpose() * gamma;

        EXPECT_TRUE(via_smallCoAd.isApprox(via_adTrans, 1e-12))
            << "ãd_γ ξ ≠ ad_ξ^T γ — la dualité de l'Appendice B est violée";
    }
}

// ── 10. Antisymétrie : (ãd_γ)^T = -ãd_γ ──────────────────────────────────────

TEST(SE3SmallCoAd, IsAntisymmetric) {
    // Tous les blocs sont des matrices hat (antisymétriques), donc ãd l'est aussi.
    // Cette propriété permet la simplification de Eq. 66 :
    //   -N^i (ãd_S)^T K_α^j = +N^i ãd_S K_α^j
    for (int trial = 0; trial < 10; ++trial) {
        const Vec6 gamma = Vec6::Random();
        const Mat6 ad_tilde = SE3d::computeSmallCoAd(gamma);

        EXPECT_TRUE(ad_tilde.transpose().isApprox(-ad_tilde, 1e-14))
            << "(ãd_γ)^T ≠ -ãd_γ — non-antisymétrique";
    }
}

// ── 11. ãd_0 = 0 ─────────────────────────────────────────────────────────────

TEST(SE3SmallCoAd, ZeroDualGivesZeroOperator) {
    const Vec6 zero = Vec6::Zero();
    EXPECT_TRUE(SE3d::computeSmallCoAd(zero).isZero(1e-14));
}

// ── 12. Linéarité en γ ───────────────────────────────────────────────────────

TEST(SE3SmallCoAd, LinearInDualArgument) {
    // ãd_{αγ₁ + βγ₂} = α ãd_{γ₁} + β ãd_{γ₂}
    const Vec6 g1 = Vec6::Random();
    const Vec6 g2 = Vec6::Random();
    const double a = 1.7, b = -0.4;

    const Mat6 lhs = SE3d::computeSmallCoAd(a * g1 + b * g2);
    const Mat6 rhs = a * SE3d::computeSmallCoAd(g1) + b * SE3d::computeSmallCoAd(g2);

    EXPECT_TRUE(lhs.isApprox(rhs, 1e-14))
        << "ãd n'est pas linéaire en γ";
}
