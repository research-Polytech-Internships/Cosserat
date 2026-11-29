/******************************************************************************
 * Cosserat plugin — LegendrePolynomialsMapping                               *
 *                                                                            *
 * Mapping alone (Vec3 and Vec6): values, applyJ / applyJT (forces and        *
 * constraints), refusal of inconsistent data.                                *
 *                                                                            *
 * Whole chain  coefficients -> LegendrePolynomialsMapping -> strains         *
 * -> Strain2FramesCosseratMapping -> frames, with BeamHookeLawForceField on  *
 * the strains: static equilibrium of a cantilever compared with reference    *
 * solutions (end moment, small end force, elastica), convergence with the    *
 * number of polynomials and of sections. With Vec6: end moment, axial and    *
 * transverse end forces (stretch and shear).                                 *
 ******************************************************************************/

#include <Cosserat/forcefield/standard/BeamHookeLawForceField.h>
#include <Cosserat/mapping/LegendrePolynomialsMapping.h>
#include <Cosserat/mapping/Strain2FramesCosseratMapping.h>

#include <gtest/gtest.h>

#include <sofa/component/statecontainer/MechanicalObject.h>
#include <sofa/core/ConstraintParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/VecId.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/testing/BaseTest.h>

#include <Eigen/Dense>

#include <cmath>
#include <limits>
#include <random>
#include <sstream>
#include <vector>

namespace
{

using sofa::component::statecontainer::MechanicalObject;
using sofa::defaulttype::Rigid3Types;
using sofa::defaulttype::Vec3Types;
using sofa::defaulttype::Vec6Types;
using Vec3 = sofa::type::Vec3;
template<class DataTypes>
using LegendreMappingOf = Cosserat::mapping::LegendrePolynomialsMapping<DataTypes, DataTypes>;
using ComponentState = sofa::core::objectmodel::ComponentState;
using RigidState = MechanicalObject<Rigid3Types>;

namespace vec_id = sofa::core::vec_id;

/// P_0 ... P_5 written out, independently of the implementation
double legendre(const unsigned int n, const double x)
{
    switch (n)
    {
    case 0: return 1.0;
    case 1: return x;
    case 2: return (3 * x * x - 1) / 2;
    case 3: return (5 * x * x * x - 3 * x) / 2;
    case 4: return (35 * std::pow(x, 4) - 30 * x * x + 3) / 8;
    case 5: return (63 * std::pow(x, 5) - 70 * x * x * x + 15 * x) / 8;
    default: return std::numeric_limits<double>::quiet_NaN();
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The mapping alone
// ---------------------------------------------------------------------------------------------------------------

template<class DataTypes>
struct MappingRig
{
    using VecCoord = typename DataTypes::VecCoord;
    using VecDeriv = typename DataTypes::VecDeriv;
    using MatrixDeriv = typename DataTypes::MatrixDeriv;
    using State = MechanicalObject<DataTypes>;
    using Mapping = LegendreMappingOf<DataTypes>;

    sofa::simulation::Node::SPtr root;
    typename State::SPtr coefficients;
    typename State::SPtr values;
    typename Mapping::SPtr mapping;

    std::mt19937 generator{4321};

    MappingRig(const unsigned int order, const std::vector<double> &abscissae, const std::size_t nbCoefficients)
    {
        root = sofa::simulation::getSimulation()->createNewNode("root");
        auto parent = root->createChild("coefficients");
        auto child = parent->createChild("values");
        coefficients = sofa::core::objectmodel::New<State>();
        parent->addObject(coefficients);
        values = sofa::core::objectmodel::New<State>();
        child->addObject(values);
        mapping = sofa::core::objectmodel::New<Mapping>();
        child->addObject(mapping);
        mapping->setModels(coefficients.get(), values.get());
        mapping->d_order.setValue(order);
        mapping->d_vectorOfCurvilinearAbscissa.setValue(
                sofa::type::vector<double>(abscissae.begin(), abscissae.end()));

        coefficients->resize(nbCoefficients);
        values->resize(abscissae.size() > 1 ? abscissae.size() - 1 : 1);
        coefficients->write(vec_id::write_access::position)->setValue(random(nbCoefficients));
        coefficients->write(vec_id::write_access::velocity)->setValue(random(nbCoefficients));
    }

    ~MappingRig() { sofa::simulation::node::unload(root); }

    VecDeriv random(const std::size_t size)
    {
        std::uniform_real_distribution<double> distribution(-1.0, 1.0);
        VecDeriv v(size);
        for (auto &item : v)
            for (unsigned int j = 0; j < DataTypes::deriv_total_size; ++j)
                item[j] = distribution(generator);
        return v;
    }

    bool isValid() const { return mapping->d_componentState.getValue() != ComponentState::Invalid; }

    VecCoord apply()
    {
        mapping->apply(sofa::core::mechanicalparams::defaultInstance(), *values->write(vec_id::write_access::position),
                       *coefficients->read(vec_id::read_access::position));
        return values->read(vec_id::read_access::position)->getValue();
    }

    VecDeriv applyJ()
    {
        mapping->applyJ(sofa::core::mechanicalparams::defaultInstance(), *values->write(vec_id::write_access::velocity),
                        *coefficients->read(vec_id::read_access::velocity));
        return values->read(vec_id::read_access::velocity)->getValue();
    }

    /// Adds J^T childForces to parentForces
    void applyJT(const VecDeriv &childForces, VecDeriv &parentForces)
    {
        sofa::Data<VecDeriv> in, out;
        in.setValue(childForces);
        out.setValue(parentForces);
        mapping->applyJT(sofa::core::mechanicalparams::defaultInstance(), out, in);
        parentForces = out.getValue();
    }

    void applyJT(const MatrixDeriv &childRows, sofa::Data<MatrixDeriv> &parentRows)
    {
        sofa::Data<MatrixDeriv> in;
        in.setValue(childRows);
        mapping->applyJT(sofa::core::constraintparams::defaultInstance(), parentRows, in);
    }
};

template<class DataTypes>
class LegendrePolynomialsMappingTest : public sofa::testing::BaseTest
{
};

using StrainTypes = ::testing::Types<Vec3Types, Vec6Types>;
TYPED_TEST_SUITE(LegendrePolynomialsMappingTest, StrainTypes);

const std::vector<double> sectionEnds{0.123, 0.2, 0.35, 0.6, 0.8, 0.9, 1.0}; // the first value is not used

TYPED_TEST(LegendrePolynomialsMappingTest, polynomialsMatchTheirClosedForm)
{
    for (const double x : {-1.0, -0.7, -0.2, 0.0, 0.3, 0.55, 1.0})
        for (unsigned int n = 0; n <= 5; ++n)
            EXPECT_NEAR(LegendreMappingOf<TypeParam>::legendrePoly(n, x), legendre(n, x), 1e-14) << "P_" << n << "(" << x << ")";
}

/// Pins the meaning of the coefficients: output i is the series at abscissa i+1.
TYPED_TEST(LegendrePolynomialsMappingTest, outputIsTheSeriesAtTheFollowingAbscissa)
{
    MappingRig<TypeParam> rig(6, sectionEnds, 6);
    rig.mapping->init();
    ASSERT_TRUE(rig.isValid());
    const auto out = rig.apply();
    const auto &c = rig.coefficients->read(vec_id::read_access::position)->getValue();
    ASSERT_EQ(out.size(), sectionEnds.size() - 1);
    for (std::size_t i = 0; i < out.size(); ++i)
    {
        typename TypeParam::Coord expected;
        expected.clear();
        for (unsigned int j = 0; j < c.size(); ++j)
            expected += c[j] * legendre(j, sectionEnds[i + 1]);
        EXPECT_LT((out[i] - expected).norm(), 1e-13) << "output " << i;
    }
}

TYPED_TEST(LegendrePolynomialsMappingTest, applyJIsTheDerivativeOfApply)
{
    MappingRig<TypeParam> rig(5, sectionEnds, 5);
    rig.mapping->init();
    const auto c0 = rig.coefficients->read(vec_id::read_access::position)->getValue();
    const auto dc = rig.coefficients->read(vec_id::read_access::velocity)->getValue();
    const auto velocity = rig.applyJ();

    const double t = 1e-6;
    auto moved = [&](const double step) {
        auto c = c0;
        for (std::size_t j = 0; j < c.size(); ++j)
            c[j] += dc[j] * step;
        rig.coefficients->write(vec_id::write_access::position)->setValue(c);
        return rig.apply();
    };
    const auto plus = moved(t);
    const auto minus = moved(-t);
    ASSERT_EQ(velocity.size(), plus.size());
    for (std::size_t i = 0; i < velocity.size(); ++i)
        EXPECT_LT((velocity[i] - (plus[i] - minus[i]) / (2 * t)).norm(), 1e-8) << "output " << i;
}

TYPED_TEST(LegendrePolynomialsMappingTest, applyJTIsTheTransposeOfApplyJAndAccumulates)
{
    MappingRig<TypeParam> rig(5, sectionEnds, 5);
    rig.mapping->init();
    const auto dc = rig.coefficients->read(vec_id::read_access::velocity)->getValue();
    const auto velocity = rig.applyJ();
    const auto childForces = rig.random(velocity.size());
    const auto previous = rig.random(dc.size());

    auto parentForces = previous;
    rig.applyJT(childForces, parentForces);

    ASSERT_EQ(parentForces.size(), dc.size());
    double childPower = 0, parentPower = 0;
    for (std::size_t i = 0; i < velocity.size(); ++i)
        childPower += velocity[i] * childForces[i];
    for (std::size_t j = 0; j < dc.size(); ++j)
        parentPower += dc[j] * (parentForces[j] - previous[j]);
    EXPECT_NEAR(childPower, parentPower, 1e-12);
}

TYPED_TEST(LegendrePolynomialsMappingTest, constraintsFollowTheForces)
{
    MappingRig<TypeParam> rig(4, sectionEnds, 4);
    rig.mapping->init();
    const auto h = rig.random(6);

    typename TypeParam::MatrixDeriv childRows;
    {
        auto first = childRows.writeLine(0);
        first.addCol(1, h[1]);
        first.addCol(4, h[4]);
        auto second = childRows.writeLine(3);
        second.addCol(5, h[5]);
    }
    sofa::Data<typename TypeParam::MatrixDeriv> parentRows;
    rig.applyJT(childRows, parentRows);

    auto expect = [&](const unsigned int row, const std::vector<unsigned int> &children) {
        typename TypeParam::VecDeriv childForces(6);
        for (const auto i : children)
            childForces[i] = h[i];
        typename TypeParam::VecDeriv expected(4);
        rig.applyJT(childForces, expected);

        const auto line = parentRows.getValue().readLine(row);
        ASSERT_NE(line, parentRows.getValue().end()) << "row " << row;
        typename TypeParam::VecDeriv obtained(4);
        for (auto col = line.begin(); col != line.end(); ++col)
        {
            ASSERT_LT(col.index(), obtained.size());
            obtained[col.index()] += col.val();
        }
        for (unsigned int j = 0; j < 4; ++j)
            EXPECT_LT((obtained[j] - expected[j]).norm(), 1e-13) << "row " << row << ", coefficient " << j;
    };
    expect(0, {1, 4});
    expect(3, {5});
}

TYPED_TEST(LegendrePolynomialsMappingTest, fewerControlPointsThanPolynomialsUseTheFirstOnes)
{
    MappingRig<TypeParam> rig(5, sectionEnds, 2);
    {
        EXPECT_MSG_EMIT(Warning);
        rig.mapping->init();
    }
    ASSERT_TRUE(rig.isValid());
    const auto out = rig.apply();
    const auto &c = rig.coefficients->read(vec_id::read_access::position)->getValue();
    for (std::size_t i = 0; i < out.size(); ++i)
        EXPECT_LT((out[i] - (c[0] + c[1] * sectionEnds[i + 1])).norm(), 1e-13);
    typename TypeParam::VecDeriv forces;
    rig.applyJT(rig.random(out.size()), forces);
    EXPECT_EQ(forces.size(), 2u);
}

TYPED_TEST(LegendrePolynomialsMappingTest, moreControlPointsThanOutputPointsAreReported)
{
    MappingRig<TypeParam> rig(4, {0., 0.5, 1.}, 4);
    EXPECT_MSG_EMIT(Warning);
    rig.mapping->init();
    EXPECT_TRUE(rig.isValid());
}

TYPED_TEST(LegendrePolynomialsMappingTest, moreControlPointsThanPolynomialsAreRefused)
{
    MappingRig<TypeParam> rig(3, sectionEnds, 5);
    {
        EXPECT_MSG_EMIT(Error);
        rig.mapping->init();
    }
    EXPECT_FALSE(rig.isValid());

    // disabled: no access out of the coefficient matrix, nothing written
    const auto untouched = rig.values->read(vec_id::read_access::position)->getValue();
    EXPECT_EQ(rig.apply(), untouched);
    rig.applyJ();
    const auto previous = rig.random(5);
    auto parentForces = previous;
    rig.applyJT(rig.random(6), parentForces);
    EXPECT_EQ(parentForces, previous);
    typename TypeParam::MatrixDeriv childRows;
    childRows.writeLine(0).addCol(1, rig.random(1)[0]);
    sofa::Data<typename TypeParam::MatrixDeriv> parentRows;
    rig.applyJT(childRows, parentRows);
    EXPECT_TRUE(parentRows.getValue().begin() == parentRows.getValue().end());
}

TYPED_TEST(LegendrePolynomialsMappingTest, controlPointsAddedAfterInitAreRefused)
{
    MappingRig<TypeParam> rig(3, sectionEnds, 3);
    rig.mapping->init();
    ASSERT_TRUE(rig.isValid());
    rig.coefficients->resize(7);
    {
        EXPECT_MSG_EMIT(Error);
        rig.apply();
    }
    EXPECT_FALSE(rig.isValid());
    rig.applyJ(); // silent, and no out-of-bounds access
    typename TypeParam::VecDeriv parentForces;
    rig.applyJT(rig.random(6), parentForces);
}

TYPED_TEST(LegendrePolynomialsMappingTest, indicesBeyondTheOutputAreRefused)
{
    MappingRig<TypeParam> rig(3, sectionEnds, 3);
    rig.mapping->init();
    {
        const auto previous = rig.random(3);
        auto parentForces = previous;
        EXPECT_MSG_EMIT(Error);
        rig.applyJT(rig.random(9), parentForces);
        EXPECT_EQ(parentForces, previous);
    }
    {
        typename TypeParam::MatrixDeriv childRows;
        childRows.writeLine(0).addCol(8, rig.random(1)[0]);
        sofa::Data<typename TypeParam::MatrixDeriv> parentRows;
        EXPECT_MSG_EMIT(Error);
        rig.applyJT(childRows, parentRows);
    }
}

TYPED_TEST(LegendrePolynomialsMappingTest, unusableAbscissaeAndOrderAreRefused)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    struct Case
    {
        const char *name;
        unsigned int order;
        std::vector<double> abscissae;
    };
    const std::vector<Case> cases{
        {"beyond 1 (abscissae not normalised)", 3, {0., 0.5, 1.5}},
        {"below -1", 3, {0., -1.2, 0.5}},
        {"not a number", 3, {0., nan}},
        {"a single abscissa", 3, {0.}},
        {"no abscissa", 3, {}},
        {"no polynomial", 0, {0., 0.5, 1.}},
    };
    for (const auto &item : cases)
    {
        SCOPED_TRACE(item.name);
        MappingRig<TypeParam> rig(item.order, item.abscissae, 1);
        {
            EXPECT_MSG_EMIT(Error);
            EXPECT_NO_THROW(rig.mapping->init());
        }
        EXPECT_FALSE(rig.isValid());
        rig.apply();
        rig.applyJ();
    }
}

TYPED_TEST(LegendrePolynomialsMappingTest, roundingErrorOnTheLastAbscissaIsAccepted)
{
    MappingRig<TypeParam> rig(3, {0., 0.5, 1.0 + 1e-12}, 2);
    {
        EXPECT_MSG_EMIT(Warning);
        EXPECT_NO_THROW(rig.mapping->init());
    }
    ASSERT_TRUE(rig.isValid());
    const auto out = rig.apply();
    const auto &c = rig.coefficients->read(vec_id::read_access::position)->getValue();
    EXPECT_LT((out[1] - (c[0] + c[1])).norm(), 1e-13);
}

// ---------------------------------------------------------------------------------------------------------------
// Cantilever: coefficients -> strains -> frames, Hooke law on the strains
// ---------------------------------------------------------------------------------------------------------------

/// Abscissa t at which the series gives the strain of the section [a, b] of a rod of length L
enum class Evaluation
{
    MiddleOnMinusOneOne, ///< t = (a + b) / L - 1 (legendreAbscissae in nonLinearCosserat.py)
    RightEnd,            ///< t = b / L
    Middle               ///< t = (a + b) / (2 L)
};

template<class T>
void setData(sofa::core::objectmodel::Base &object, const std::string &name, const T &value)
{
    auto *data = dynamic_cast<sofa::Data<T> *>(object.findData(name));
    ASSERT_NE(data, nullptr) << name;
    data->setValue(value);
}

/// With Vec3 the stiffnesses are given (EI, GI). With Vec6 they come from a circular section of the given radius and
/// Poisson's ratio, whose Young's modulus gives the same EI.
template<class DataTypes>
struct Cantilever
{
    using State = MechanicalObject<DataTypes>;
    using LegendreMapping = LegendreMappingOf<DataTypes>;
    using FramesMapping = Cosserat::mapping::Strain2FramesCosseratMapping<DataTypes, Rigid3Types, Rigid3Types>;
    using HookeLaw = sofa::component::forcefield::BeamHookeLawForceField<DataTypes>;
    static constexpr unsigned int N = DataTypes::deriv_total_size;

    static constexpr double length = 2.0;
    static constexpr double EI = 3.0;
    static constexpr double GI = 2.0;
    static constexpr double radius = 0.4;
    static constexpr double poisson = 0.25;

    static double young() { return EI / (M_PI * std::pow(radius, 4) / 4); }
    static double EA() { return young() * M_PI * radius * radius; }
    static double GA() { return EA() / (2 * (1 + poisson)); }

    sofa::simulation::Node::SPtr root;
    typename State::SPtr coefficients;
    typename State::SPtr strains;
    RigidState::SPtr base;
    RigidState::SPtr frames;
    typename LegendreMapping::SPtr legendreMapping;
    typename FramesMapping::SPtr framesMapping;
    typename HookeLaw::SPtr hooke;
    unsigned int order;
    std::size_t nbSections;

    Cantilever(const std::size_t sections, const unsigned int polynomials,
               const Evaluation evaluation = Evaluation::MiddleOnMinusOneOne)
        : order(polynomials), nbSections(sections)
    {
        const double h = length / static_cast<double>(sections);
        sofa::type::vector<double> curvAbs{0.}, abscissae{0.};
        for (std::size_t i = 1; i <= sections; ++i)
        {
            const double b = (i == sections) ? length : h * static_cast<double>(i);
            curvAbs.push_back(b);
            switch (evaluation)
            {
            case Evaluation::MiddleOnMinusOneOne: abscissae.push_back((2 * b - h) / length - 1); break;
            case Evaluation::RightEnd: abscissae.push_back(b / length); break;
            case Evaluation::Middle: abscissae.push_back((b - h / 2) / length); break;
            }
        }

        root = sofa::simulation::getSimulation()->createNewNode("root");
        auto coefficientNode = root->createChild("coefficients");
        auto strainNode = coefficientNode->createChild("strains");
        auto baseNode = root->createChild("base");
        auto frameNode = strainNode->createChild("frames");

        coefficients = sofa::core::objectmodel::New<State>();
        coefficientNode->addObject(coefficients);
        coefficients->resize(order);

        strains = sofa::core::objectmodel::New<State>();
        strainNode->addObject(strains);
        strains->resize(sections);
        strains->write(vec_id::write_access::restPosition)->setValue(typename DataTypes::VecCoord(sections));

        legendreMapping = sofa::core::objectmodel::New<LegendreMapping>();
        strainNode->addObject(legendreMapping);
        legendreMapping->setModels(coefficients.get(), strains.get());
        legendreMapping->d_order.setValue(order);
        legendreMapping->d_vectorOfCurvilinearAbscissa.setValue(abscissae);

        base = sofa::core::objectmodel::New<RigidState>();
        baseNode->addObject(base);
        base->resize(1);
        base->write(vec_id::write_access::position)
                ->setValue({Rigid3Types::Coord(Vec3(0, 0, 0), sofa::type::Quat<SReal>(0, 0, 0, 1))});

        frames = sofa::core::objectmodel::New<RigidState>();
        frameNode->addObject(frames);
        frames->resize(2); // base and tip

        framesMapping = sofa::core::objectmodel::New<FramesMapping>();
        frameNode->addObject(framesMapping);
        framesMapping->addInputModel1(strains.get());
        framesMapping->addInputModel2(base.get());
        framesMapping->addOutputModel(frames.get());
        setData(*framesMapping, "curv_abs_input", curvAbs);
        setData(*framesMapping, "curv_abs_output", sofa::type::vector<double>{0., length});

        hooke = sofa::core::objectmodel::New<HookeLaw>();
        strainNode->addObject(hooke);
        std::ostringstream lengths;
        lengths.precision(17);
        for (std::size_t i = 0; i < sections; ++i)
            lengths << curvAbs[i + 1] - curvAbs[i] << " ";
        EXPECT_TRUE(hooke->findData("length")->read(lengths.str()));
        if constexpr (N == 3)
        {
            EXPECT_TRUE(hooke->findData("useInertiaParams")->read("1"));
            EXPECT_TRUE(hooke->findData("EI")->read(std::to_string(EI)));
            EXPECT_TRUE(hooke->findData("GI")->read(std::to_string(GI)));
            EXPECT_TRUE(hooke->findData("EA")->read("1"));
            EXPECT_TRUE(hooke->findData("GA")->read("1"));
        }
        else
        {
            std::ostringstream modulus;
            modulus.precision(17);
            modulus << young();
            EXPECT_TRUE(hooke->findData("radius")->read(std::to_string(radius)));
            EXPECT_TRUE(hooke->findData("youngModulus")->read(modulus.str()));
            EXPECT_TRUE(hooke->findData("poissonRatio")->read(std::to_string(poisson)));
        }

        legendreMapping->init();
        framesMapping->init();
        hooke->init();
    }

    ~Cantilever() { sofa::simulation::node::unload(root); }

    void setCoefficients(const Eigen::VectorXd &c)
    {
        auto x = sofa::helper::getWriteAccessor(*coefficients->write(vec_id::write_access::position));
        for (unsigned int j = 0; j < order; ++j)
            for (unsigned int k = 0; k < N; ++k)
                x[j][k] = c[N * j + k];
    }

    /// Out-of-balance force on the coefficients under the wrench (force, torque; world frame) applied at the tip
    Eigen::VectorXd residual(const Eigen::VectorXd &c, const Rigid3Types::Deriv &tipWrench)
    {
        const auto *mparams = sofa::core::mechanicalparams::defaultInstance();
        setCoefficients(c);
        legendreMapping->apply(mparams, *strains->write(vec_id::write_access::position),
                               *coefficients->read(vec_id::read_access::position));
        framesMapping->apply(mparams, {frames->write(vec_id::write_access::position)},
                             {strains->read(vec_id::read_access::position)},
                             {base->read(vec_id::read_access::position)});
        // applyJ refreshes the tangent operators used by applyJT
        framesMapping->applyJ(mparams, {frames->write(vec_id::write_access::velocity)},
                              {strains->read(vec_id::read_access::velocity)},
                              {base->read(vec_id::read_access::velocity)});

        strains->write(vec_id::write_access::force)->setValue(typename DataTypes::VecDeriv(nbSections));
        hooke->addForce(mparams, *strains->write(vec_id::write_access::force),
                        *strains->read(vec_id::read_access::position),
                        *strains->read(vec_id::read_access::velocity));

        Rigid3Types::VecDeriv frameForces(2);
        frameForces[1] = tipWrench;
        frames->write(vec_id::write_access::force)->setValue(frameForces);
        base->write(vec_id::write_access::force)->setValue(Rigid3Types::VecDeriv(1));
        framesMapping->applyJT(mparams, {strains->write(vec_id::write_access::force)},
                               {base->write(vec_id::write_access::force)},
                               {frames->read(vec_id::read_access::force)});

        coefficients->write(vec_id::write_access::force)->setValue(typename DataTypes::VecDeriv(order));
        legendreMapping->applyJT(mparams, *coefficients->write(vec_id::write_access::force),
                                 *strains->read(vec_id::read_access::force));
        const auto &f = coefficients->read(vec_id::read_access::force)->getValue();
        Eigen::VectorXd r(N * order);
        for (unsigned int j = 0; j < order; ++j)
            for (unsigned int k = 0; k < N; ++k)
                r[N * j + k] = f[j][k];
        return r;
    }

    /// d residual / d coefficients, by central differences
    Eigen::MatrixXd jacobian(const Eigen::VectorXd &c, const Rigid3Types::Deriv &tipWrench)
    {
        const double step = 1e-6;
        Eigen::MatrixXd J(c.size(), c.size());
        for (Eigen::Index j = 0; j < c.size(); ++j)
        {
            Eigen::VectorXd plus = c, minus = c;
            plus[j] += step;
            minus[j] -= step;
            J.col(j) = (residual(plus, tipWrench) - residual(minus, tipWrench)) / (2 * step);
        }
        return J;
    }

    /// Static equilibrium by Newton iterations with load stepping; returns the coefficients, frames up to date
    Eigen::VectorXd solve(const Rigid3Types::Deriv &tipWrench, const int loadSteps = 1)
    {
        Eigen::VectorXd c = Eigen::VectorXd::Zero(N * order);
        for (int load = 1; load <= loadSteps; ++load)
        {
            const Rigid3Types::Deriv wrench = tipWrench * (static_cast<double>(load) / loadSteps);
            bool converged = false;
            for (int iteration = 0; iteration < 40 && !converged; ++iteration)
            {
                const Eigen::VectorXd r = residual(c, wrench);
                const Eigen::VectorXd dc = jacobian(c, wrench).colPivHouseholderQr().solve(-r);
                c += dc;
                converged = dc.norm() < 1e-9 * (1.0 + c.norm());
            }
            EXPECT_TRUE(converged) << "no equilibrium at load step " << load;
        }
        residual(c, tipWrench);
        return c;
    }

    Rigid3Types::Coord tip() const { return frames->read(vec_id::read_access::position)->getValue()[1]; }

    typename DataTypes::VecCoord strainValues() const { return strains->read(vec_id::read_access::position)->getValue(); }
};

using CurvatureCantilever = Cantilever<Vec3Types>;
using FullCantilever = Cantilever<Vec6Types>;

/// Planar elastica: cantilever along x, dead load (0, -P) at the tip; theta'' = (P / EI) cos(theta),
/// theta(0) = 0, theta'(L) = 0. Fourth order Runge-Kutta and bisection on theta'(0).
struct Elastica
{
    double x = 0, y = 0, angle = 0;

    Elastica(const double P, const double L, const double EI)
    {
        auto shoot = [&](const double initialCurvature) {
            using State = Eigen::Vector4d; // theta, theta', x, y
            auto derivative = [&](const State &s) {
                return State(s[1], P / EI * std::cos(s[0]), std::cos(s[0]), std::sin(s[0]));
            };
            State s(0, initialCurvature, 0, 0);
            const int steps = 2000;
            const double ds = L / steps;
            for (int i = 0; i < steps; ++i)
            {
                const State k1 = derivative(s);
                const State k2 = derivative(s + ds / 2 * k1);
                const State k3 = derivative(s + ds / 2 * k2);
                const State k4 = derivative(s + ds * k3);
                s += ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
            }
            return s;
        };
        double low = -P * L / EI, high = 0;
        for (int i = 0; i < 80; ++i)
        {
            const double middle = (low + high) / 2;
            (shoot(middle)[1] > 0 ? high : low) = middle;
        }
        const auto end = shoot((low + high) / 2);
        angle = end[0];
        x = end[2];
        y = end[3];
    }
};

class LegendreCantileverTest : public sofa::testing::BaseTest
{
};

/// Pure moment at the tip, perpendicular to the rod: circular arc of curvature M / EI, whatever the discretization.
TEST_F(LegendreCantileverTest, endMomentGivesTheCircularArc)
{
    const double L = CurvatureCantilever::length, EI = CurvatureCantilever::EI;
    const double angle = 2.0; // M L / EI
    const double M = angle * EI / L;
    const Vec3 axis = Vec3(0, 1, 1) / std::sqrt(2.0);
    const Rigid3Types::Deriv wrench(Vec3(0, 0, 0), axis * M);
    const double k = M / EI;
    const Vec3 ex(1, 0, 0);
    const Vec3 expected = ex * (std::sin(angle) / k) + axis.cross(ex) * ((1 - std::cos(angle)) / k);
    const sofa::type::Quat<SReal> orientation(axis, angle);

    for (const auto &[sections, order] : std::vector<std::pair<std::size_t, unsigned int>>{
                 {1, 1}, {5, 1}, {5, 3}, {5, 5}, {16, 4}})
    {
        SCOPED_TRACE(std::to_string(sections) + " sections, order " + std::to_string(order));
        CurvatureCantilever rod(sections, order);
        rod.solve(wrench, 2);
        EXPECT_LT((rod.tip().getCenter() - expected).norm(), 1e-8);
        const auto q = rod.tip().getOrientation();
        double dot = 0;
        for (int i = 0; i < 4; ++i)
            dot += q[i] * orientation[i];
        EXPECT_NEAR(std::abs(dot), 1.0, 1e-10);
        for (const auto &strain : rod.strainValues())
            EXPECT_LT((strain - axis * k).norm(), 1e-7);
    }
}

/// Small end force (linear beam theory). With constant strain per section the tip deflection is exactly
/// F L^3 / (3 EI) (1 - h^2 / (4 L^2)) once the polynomials hold a linear curvature (order >= 2), and
/// F L^3 / (4 EI) with a constant curvature (order 1).
TEST_F(LegendreCantileverTest, smallEndForceFollowsBeamTheory)
{
    const double L = CurvatureCantilever::length, EI = CurvatureCantilever::EI;
    const double F = 1e-5 * EI / (L * L);
    const double beam = F * L * L * L / (3 * EI);
    const Rigid3Types::Deriv wrench(Vec3(0, F, 0), Vec3(0, 0, 0));

    for (const std::size_t sections : {4, 8, 16})
    {
        const double h = L / static_cast<double>(sections);
        const double discrete = beam * (1 - h * h / (4 * L * L));
        for (const unsigned int order : {2u, 3u, 4u})
        {
            SCOPED_TRACE(std::to_string(sections) + " sections, order " + std::to_string(order));
            CurvatureCantilever rod(sections, order);
            rod.solve(wrench);
            EXPECT_NEAR(rod.tip().getCenter()[1], discrete, 1e-7 * beam);
        }
        CurvatureCantilever constantCurvature(sections, 1);
        constantCurvature.solve(wrench);
        EXPECT_NEAR(constantCurvature.tip().getCenter()[1], 0.75 * beam, 1e-7 * beam);
    }
}

TEST_F(LegendreCantileverTest, elasticaReferenceMatchesPublishedValues)
{
    // Bisshopp & Drucker / Mattiasson: P L^2 / EI, vertical and horizontal tip displacements over L
    for (const auto &[load, vertical, horizontal] :
         std::vector<std::tuple<double, double, double>>{{1, 0.30172, 0.05643}, {5, 0.71379, 0.38763}})
    {
        const Elastica reference(load, 1.0, 1.0);
        EXPECT_NEAR(-reference.y, vertical, 2e-5);
        EXPECT_NEAR(1 - reference.x, horizontal, 2e-5);
    }
}

/// Large end force: the error with respect to the elastica decreases with the number of polynomials
/// (for many sections), then with the number of sections at order 2 (for enough polynomials).
TEST_F(LegendreCantileverTest, largeEndForceConvergesToTheElastica)
{
    const double L = CurvatureCantilever::length, EI = CurvatureCantilever::EI;
    const double P = 5 * EI / (L * L);
    const Rigid3Types::Deriv wrench(Vec3(0, -P, 0), Vec3(0, 0, 0));
    const Elastica reference(P, L, EI);

    auto error = [&](const std::size_t sections, const unsigned int order) {
        CurvatureCantilever rod(sections, order);
        rod.solve(wrench, 5);
        const auto tip = rod.tip().getCenter();
        EXPECT_NEAR(tip[2], 0.0, 1e-10);
        const double e = std::hypot(tip[0] - reference.x, tip[1] - reference.y) / L;
        std::cout << "[ elastica ] sections " << sections << " order " << order << " tip error / L = " << e
                  << std::endl;
        return e;
    };

    std::vector<double> byOrder;
    for (unsigned int order = 1; order <= 6; ++order)
        byOrder.push_back(error(128, order));
    EXPECT_GT(byOrder[0], 5e-2);
    EXPECT_LT(byOrder[2], byOrder[0] / 5);
    EXPECT_LT(byOrder[4], byOrder[2] / 5);
    EXPECT_LT(byOrder[5], 5e-5);

    std::vector<double> bySections;
    for (const std::size_t sections : {8, 16, 32, 64})
        bySections.push_back(error(sections, 8));
    for (std::size_t i = 1; i < bySections.size(); ++i)
        EXPECT_NEAR(std::log2(bySections[i - 1] / bySections[i]), 2.0, 0.25) << "refinement " << i;
}

/// With the abscissae of the middles on [-1, 1], the coefficients are those of the curvature at any abscissa:
/// F (L - s) / EI = F L / (2 EI) (P_0 - P_1)(2 s / L - 1) under a small end force, M / EI P_0 under an end moment.
TEST_F(LegendreCantileverTest, coefficientsDescribeTheCurvatureAlongTheRod)
{
    const double L = CurvatureCantilever::length, EI = CurvatureCantilever::EI;
    const double F = 1e-5 * EI / (L * L);
    CurvatureCantilever force(5, 4);
    const auto c = force.solve(Rigid3Types::Deriv(Vec3(0, F, 0), Vec3(0, 0, 0)));
    const double half = F * L / (2 * EI);
    Eigen::VectorXd expected = Eigen::VectorXd::Zero(c.size());
    expected[2] = half;      // curvature around z, P_0
    expected[3 + 2] = -half; // curvature around z, P_1
    EXPECT_LT((c - expected).norm(), 1e-7 * half) << c.transpose();

    const double M = 1.5 * EI / L;
    CurvatureCantilever moment(5, 4);
    const auto cMoment = moment.solve(Rigid3Types::Deriv(Vec3(0, 0, 0), Vec3(0, 0, M)), 2);
    expected.setZero();
    expected[2] = M / EI;
    EXPECT_LT((cMoment - expected).norm(), 1e-7) << cMoment.transpose();
}

/// The abscissae only choose the basis: polynomials of degree < order of the section index. The shape of the rod
/// is the same, the coefficients are not.
TEST_F(LegendreCantileverTest, evaluationAbscissaeChangeTheCoefficientsNotTheShape)
{
    const double L = CurvatureCantilever::length, EI = CurvatureCantilever::EI;
    const Rigid3Types::Deriv wrench(Vec3(0, -3 * EI / (L * L), 0.5 * EI / (L * L)), Vec3(0.3, 0, 0));

    CurvatureCantilever reference(8, 4);
    const auto c = reference.solve(wrench, 4);
    for (const auto evaluation : {Evaluation::RightEnd, Evaluation::Middle})
    {
        CurvatureCantilever other(8, 4, evaluation);
        const auto cOther = other.solve(wrench, 4);
        EXPECT_LT((other.tip().getCenter() - reference.tip().getCenter()).norm(), 1e-8);
        const auto strains = reference.strainValues();
        const auto otherStrains = other.strainValues();
        for (std::size_t i = 0; i < strains.size(); ++i)
            EXPECT_LT((strains[i] - otherStrains[i]).norm(), 1e-7);
        EXPECT_GT((c - cOther).norm(), 1e-2);
    }
}

/// Condition number of the stiffness seen by the control points, for many polynomials: a few tens on [-1, 1],
/// beyond the inverse of the double precision with s / L in [0, 1].
TEST_F(LegendreCantileverTest, intervalMinusOneOneKeepsTheStiffnessWellConditioned)
{
    const Rigid3Types::Deriv noLoad(Vec3(0, 0, 0), Vec3(0, 0, 0));
    auto condition = [&](const Evaluation evaluation) {
        CurvatureCantilever rod(64, 12, evaluation);
        const auto J = rod.jacobian(Eigen::VectorXd::Zero(3 * rod.order), noLoad);
        const auto singular = Eigen::JacobiSVD<Eigen::MatrixXd>(J).singularValues();
        const double value = singular[0] / singular[singular.size() - 1];
        std::cout << "[ condition ] 64 sections, order 12, evaluation " << static_cast<int>(evaluation) << " : "
                  << value << std::endl;
        return value;
    };
    EXPECT_LT(condition(Evaluation::MiddleOnMinusOneOne), 100);
    EXPECT_GT(condition(Evaluation::RightEnd), 1e8);
}

// ---------------------------------------------------------------------------------------------------------------
// Vec6: torsion, bending, stretch and shear, each with its own series
// ---------------------------------------------------------------------------------------------------------------

using Vec6 = sofa::type::Vec<6, double>;

TEST_F(LegendreCantileverTest, vec6EndMomentGivesTheCircularArcWithoutStretchOrShear)
{
    const double L = FullCantilever::length, EI = FullCantilever::EI;
    const double angle = 2.0; // M L / EI
    const double M = angle * EI / L;
    const Vec3 axis = Vec3(0, 1, 1) / std::sqrt(2.0);
    const double k = M / EI;
    const Vec3 ex(1, 0, 0);
    const Vec3 expected = ex * (std::sin(angle) / k) + axis.cross(ex) * ((1 - std::cos(angle)) / k);

    for (const auto &[sections, order] : std::vector<std::pair<std::size_t, unsigned int>>{{1, 1}, {5, 3}, {16, 4}})
    {
        SCOPED_TRACE(std::to_string(sections) + " sections, order " + std::to_string(order));
        FullCantilever rod(sections, order);
        rod.solve(Rigid3Types::Deriv(Vec3(0, 0, 0), axis * M), 2);
        EXPECT_LT((rod.tip().getCenter() - expected).norm(), 1e-8);
        const Vec6 strainOfTheArc(0, axis[1] * k, axis[2] * k, 0, 0, 0);
        for (const auto &strain : rod.strainValues())
            EXPECT_LT((strain - strainOfTheArc).norm(), 1e-7) << strain;
    }
}

TEST_F(LegendreCantileverTest, vec6AxialEndForceStretchesTheRod)
{
    const double L = FullCantilever::length, stretch = 0.1;
    const Rigid3Types::Deriv wrench(Vec3(stretch * FullCantilever::EA(), 0, 0), Vec3(0, 0, 0));

    for (const auto &[sections, order] : std::vector<std::pair<std::size_t, unsigned int>>{{1, 1}, {5, 3}, {16, 4}})
    {
        SCOPED_TRACE(std::to_string(sections) + " sections, order " + std::to_string(order));
        FullCantilever rod(sections, order);
        rod.solve(wrench);
        EXPECT_LT((rod.tip().getCenter() - Vec3(L * (1 + stretch), 0, 0)).norm(), 1e-8);
        for (const auto &strain : rod.strainValues())
            EXPECT_LT((strain - Vec6(0, 0, 0, stretch, 0, 0)).norm(), 1e-8) << strain;
    }
}

/// Small transverse end force: the deflection of the curvature-only rod (see smallEndForceFollowsBeamTheory), plus the
/// shear F L / GA.
TEST_F(LegendreCantileverTest, vec6SmallTransverseForceAddsShearToBending)
{
    const double L = FullCantilever::length, EI = FullCantilever::EI;
    const double F = 1e-5 * EI / (L * L);
    const double bending = F * L * L * L / (3 * EI);
    const double shear = F * L / FullCantilever::GA();
    ASSERT_GT(shear, 1e-2 * bending); // large enough to be seen

    for (const std::size_t sections : {4, 8, 16})
    {
        const double h = L / static_cast<double>(sections);
        for (const unsigned int order : {2u, 3u, 4u})
        {
            for (const unsigned int axis : {1u, 2u}) // the two bending planes
            {
                SCOPED_TRACE(std::to_string(sections) + " sections, order " + std::to_string(order) + ", axis " +
                             std::to_string(axis));
                Vec3 force(0, 0, 0);
                force[axis] = F;
                FullCantilever rod(sections, order);
                rod.solve(Rigid3Types::Deriv(force, Vec3(0, 0, 0)));
                EXPECT_NEAR(rod.tip().getCenter()[axis], bending * (1 - h * h / (4 * L * L)) + shear,
                            1e-6 * bending);
            }
        }
    }
}

} // namespace
