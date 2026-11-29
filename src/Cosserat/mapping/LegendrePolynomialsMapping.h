//
// Created by younes on 17/11/2021.
//
#pragma once
#include <Cosserat/config.h>
#include <Cosserat/mapping/BaseCosseratMapping.h>

#include <boost/math/special_functions/legendre.hpp>
#include <sofa/core/BaseMapping.h>
#include <sofa/core/Mapping.h>
#include <sofa/core/config.h>
#include <sofa/defaulttype/SolidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/helper/ColorMap.h>


namespace Cosserat::mapping {
	using sofa::Data;
	using sofa::core::objectmodel::BaseContext;
	using sofa::defaulttype::SolidTypes;
	using sofa::type::vector;
	using std::get;

	/*!
	 * \class LegendrePolynomialsMapping
	 * @brief Computes positions based on Legendre polynomials coefficients.
	 *
	 * The input DOFs c_j (control points) are the coefficients of a Legendre series; output point i is
	 *
	 *       out_i = sum_j c_j P_j(t_{i+1}),    t = curvAbscissa (values in [-1, 1], t_0 is not used).
	 *
	 * Each component has its own series, with the same polynomials. Two templates are available: Vec3 (torsion and
	 * bending of a Cosserat rod: no stretch, no shear) and Vec6 (torsion, bending, stretch, shear y and z, in the
	 * order of Strain2FramesCosseratMapping). With the latter mapping the stretch is measured from 1: null control
	 * points give a straight, unstretched rod.
	 *
	 * The abscissae are chosen by the scene. For Cosserat rods (see nonLinearCosserat.py in the examples),
	 * t_{i+1} = 2 s_mid / L - 1 with s_mid the middle of section i: the strain of a section is the value of the
	 * series at its middle, and it stays constant inside the section. The interval [-1, 1] keeps the system
	 * well conditioned when 'order' grows, unlike s / L in [0, 1].
	 *
	 * The number of control points must not exceed 'order' (number of polynomials): otherwise an error is
	 * reported and the mapping is disabled.
	 */

	template<class TIn, class TOut>
	class LegendrePolynomialsMapping : public sofa::core::Mapping<TIn, TOut> {
	public:
		SOFA_CLASS(SOFA_TEMPLATE2(LegendrePolynomialsMapping, TIn, TOut),
				   SOFA_TEMPLATE2(sofa::core::Mapping, TIn, TOut));
		typedef sofa::core::Mapping<TIn, TOut> Inherit;
		typedef TIn In;
		typedef TOut Out;
		typedef Out OutDataTypes;
		typedef typename Out::VecCoord VecCoord;
		typedef typename Out::VecDeriv VecDeriv;
		typedef typename Out::Coord Coord;
		typedef typename Out::Deriv OutDeriv;
		typedef typename Out::MatrixDeriv OutMatrixDeriv;
		typedef typename In::Real InReal;
		typedef typename In::Deriv InDeriv;
		typedef typename In::VecCoord InVecCoord;
		typedef typename In::VecDeriv InVecDeriv;
		typedef typename In::MatrixDeriv InMatrixDeriv;
		typedef typename Coord::value_type Real;
		using ComponentState = sofa::core::objectmodel::ComponentState;

		Data<unsigned int> d_order; ///< Number of Legendre polynomials (degrees 0 to order-1)
		Data<vector<double>> d_vectorOfCurvilinearAbscissa; ///< Evaluation abscissae in [-1, 1], the first is skipped

	protected:
		LegendrePolynomialsMapping();

		~LegendrePolynomialsMapping() override = default;
		vector<vector<double>> m_matOfCoeffs; ///< P_j(t_{i+1}): one row per output point, 'order' columns

		/// Fills m_matOfCoeffs; false (with an error message) if 'order' or 'curvAbscissa' cannot be used
		bool computeCoefficients();
		/// false if the mapping is disabled, or if the input state holds more control points than polynomials
		bool checkInputSize(std::size_t nbControlPoints);

	public:
		/// Compute the local coordinates based on the current output coordinates.

		void init() override;
		void reinit() override;
		static double legendrePoly(unsigned int n, const double x);

		void apply(const sofa::core::MechanicalParams *mparams, Data<VecCoord> &out,
				   const Data<InVecCoord> &in) override;

		void applyJ(const sofa::core::MechanicalParams *mparams, Data<VecDeriv> &out,
					const Data<InVecDeriv> &in) override;

		void applyJT(const sofa::core::MechanicalParams *mparams, Data<InVecDeriv> &out,
					 const Data<VecDeriv> &in) override;

		void applyJT(const sofa::core::ConstraintParams *cparams, Data<InMatrixDeriv> &out,
					 const Data<OutMatrixDeriv> &in) override;

		void draw(const sofa::core::visual::VisualParams *vparams) override {}
	};

#if !defined(SOFA_COSSERAT_CPP_LegendrePolynomialsMapping)
	extern template class SOFA_COSSERAT_API
			LegendrePolynomialsMapping<sofa::defaulttype::Vec3Types, sofa::defaulttype::Vec3Types>;
	extern template class SOFA_COSSERAT_API
			LegendrePolynomialsMapping<sofa::defaulttype::Vec6Types, sofa::defaulttype::Vec6Types>;
#endif

} // namespace Cosserat::mapping
