//
// Created by younes on 17/11/2021.
//
#pragma once
#include <Cosserat/config.h>
#include <Cosserat/mapping/LegendrePolynomialsMapping.h>

#include <sofa/component/mapping/nonlinear/RigidMapping.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/helper/io/Mesh.h>
#include <sofa/helper/io/SphereLoader.h>

#include <algorithm>
#include <cmath>

namespace Cosserat::mapping {

	template<class TIn, class TOut>
	LegendrePolynomialsMapping<TIn, TOut>::LegendrePolynomialsMapping() :
		Inherit(),
		d_order(initData(&d_order, (unsigned) 3, "order",
						 "Number of Legendre polynomials (degrees 0 to order-1)")),
		d_vectorOfCurvilinearAbscissa(initData(&d_vectorOfCurvilinearAbscissa, "curvAbscissa",
											   "Abscissae in [-1, 1]. The first value is skipped: output point i is "
											   "the value of the polynomials at curvAbscissa[i+1]")) {}

	template<class TIn, class TOut>
	double LegendrePolynomialsMapping<TIn, TOut>::legendrePoly(unsigned int n, const double x) {
		// Boost provides a highly optimized and mathematically correct implementation
		// of Legendre polynomials, preventing the O(2^n) recursion and Bonnet formula errors.
		return boost::math::legendre_p(n, x);
	}

	template<class TIn, class TOut>
	bool LegendrePolynomialsMapping<TIn, TOut>::computeCoefficients() {
		m_matOfCoeffs.clear();
		const auto &curvAbs = d_vectorOfCurvilinearAbscissa.getValue();
		const auto sz = curvAbs.size();
		const unsigned int nbPolynomials = d_order.getValue();

		if (nbPolynomials == 0) {
			msg_error() << "'order' (number of Legendre polynomials) must be at least 1.";
			return false;
		}
		if (sz < 2) {
			msg_error() << "'curvAbscissa' needs at least 2 values (the first one is skipped, each following one "
						   "gives one output point), got " << sz << ".";
			return false;
		}

		// boost::math::legendre_p throws outside [-1, 1]. Abscissae computed as s / length may leave the interval
		// by a rounding error only: those are clamped.
		constexpr double tolerance = 1e-9;
		for (std::size_t i = 1; i < sz; i++) {
			if (!(std::abs(curvAbs[i]) <= 1.0 + tolerance)) { // also rejects NaN
				msg_error() << "curvAbscissa[" << i << "] = " << curvAbs[i]
							<< " is outside [-1, 1], where the Legendre polynomials are defined. Normalise the "
							   "abscissae by the length of the rod.";
				return false;
			}
		}

		// Note: loop deliberately starts at i=1, skipping curvAbs[0].
		// This is kept for backward compatibility as existing scenes might rely on this shift.
		for (std::size_t i = 1; i < sz; i++) {
			const double x = std::clamp(curvAbs[i], -1.0, 1.0);
			vector<double> coeffsOf_i;
			for (unsigned int order = 0; order < nbPolynomials; order++)
				coeffsOf_i.push_back(legendrePoly(order, x));

			m_matOfCoeffs.push_back(coeffsOf_i);
		}
		return true;
	}

	template<class TIn, class TOut>
	bool LegendrePolynomialsMapping<TIn, TOut>::checkInputSize(const std::size_t nbControlPoints) {
		if (this->d_componentState.getValue() == ComponentState::Invalid || m_matOfCoeffs.empty())
			return false;

		const auto nbPolynomials = m_matOfCoeffs.front().size();
		if (nbControlPoints > nbPolynomials) {
			msg_error() << "The input state holds " << nbControlPoints << " control points but only " << nbPolynomials
						<< " Legendre polynomials are defined: increase 'order' or reduce the input state. The mapping "
						   "is disabled.";
			this->d_componentState.setValue(ComponentState::Invalid);
			return false;
		}
		return true;
	}

	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::reinit() {
		this->d_componentState.setValue(ComponentState::Valid);
		if (!computeCoefficients()) {
			this->d_componentState.setValue(ComponentState::Invalid);
			return;
		}

		if (this->getFromModel() == nullptr)
			return;
		const std::size_t nbControlPoints = this->getFromModel()->getSize();
		if (!checkInputSize(nbControlPoints))
			return;

		const auto nbPolynomials = m_matOfCoeffs.front().size();
		msg_warning_when(nbControlPoints < nbPolynomials)
				<< "Only " << nbControlPoints << " control points for " << nbPolynomials
				<< " polynomials ('order'): the polynomials of degree " << nbControlPoints << " and above are not used.";
		msg_warning_when(nbControlPoints > m_matOfCoeffs.size())
				<< nbControlPoints << " control points for " << m_matOfCoeffs.size()
				<< " output points: the control points are not determined by the output, a solver for which they are "
				   "the unknowns gets a singular system.";
	}


	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::init() {
		// Compute the coefficients for each curv_abs at all orders of the polynomials.
		// Done first: Inherit1::init() calls apply().
		reinit();

		Inherit1::init();
	}


	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::apply(const sofa::core::MechanicalParams * /*mparams*/,
													  Data<VecCoord> &dOut, const Data<InVecCoord> &dIn) {
		sofa::helper::ReadAccessor<Data<InVecCoord>> in = dIn;
		if (!checkInputSize(in.size()))
			return;
		sofa::helper::WriteOnlyAccessor<Data<VecCoord>> out = dOut;
		const auto sz = m_matOfCoeffs.size();
		out.resize(sz);

		for (std::size_t i = 0; i < sz; i++) {
			Coord Xi;
			Xi.clear();
			for (unsigned int j = 0; j < in.size(); j++)
				Xi += m_matOfCoeffs[i][j] * in[j];

			out[i] = Xi;
		}
	}

	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::applyJ(const sofa::core::MechanicalParams * /*mparams*/,
													   Data<VecDeriv> &dOut, const Data<InVecDeriv> &dIn) {
		sofa::helper::ReadAccessor<Data<InVecDeriv>> velIn = dIn;
		if (!checkInputSize(velIn.size()))
			return;
		sofa::helper::WriteOnlyAccessor<Data<VecDeriv>> velOut = dOut;

		const auto sz = m_matOfCoeffs.size();
		velOut.resize(sz);
		for (std::size_t i = 0; i < sz; ++i) {
			OutDeriv vel;
			vel.clear();
			for (unsigned int j = 0; j < velIn.size(); j++)
				vel += m_matOfCoeffs[i][j] * velIn[j];
			velOut[i] = vel;
		}
	}

	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::applyJT(const sofa::core::MechanicalParams * /*mparams*/,
														Data<InVecDeriv> &dOut, const Data<VecDeriv> &dIn) {
		const std::size_t numDofs = this->getFromModel()->getSize();
		if (!checkInputSize(numDofs))
			return;
		sofa::helper::ReadAccessor<Data<VecDeriv>> in = dIn;
		if (in.size() > m_matOfCoeffs.size()) {
			msg_error() << "applyJT: " << in.size() << " output forces for " << m_matOfCoeffs.size()
						<< " output points.";
			return;
		}
		sofa::helper::WriteAccessor<Data<InVecDeriv>> out = dOut;
		out.resize(numDofs);
		for (std::size_t cI = 0; cI < numDofs; cI++) {
			for (std::size_t i = 0; i < in.size(); ++i) {
				//@todo use alpha factor
				out[cI] += m_matOfCoeffs[i][cI] * in[i];
			}
		}
	}

	// Propagate the constraint through the Legendre polynomials mapping
	template<class TIn, class TOut>
	void LegendrePolynomialsMapping<TIn, TOut>::applyJT(const sofa::core::ConstraintParams * /*cparams*/,
														Data<InMatrixDeriv> &dOut, const Data<OutMatrixDeriv> &dIn) {
		const std::size_t numDofs = this->getFromModel()->getSize();
		if (!checkInputSize(numDofs))
			return;

		InMatrixDeriv &out = *dOut.beginEdit();
		const OutMatrixDeriv &in = dIn.getValue();

		typename Out::MatrixDeriv::RowConstIterator rowItEnd = in.end();

		for (typename Out::MatrixDeriv::RowConstIterator rowIt = in.begin(); rowIt != rowItEnd; ++rowIt) {
			typename OutMatrixDeriv::ColConstIterator colIt = rowIt.begin();
			typename OutMatrixDeriv::ColConstIterator colItEnd = rowIt.end();

			if (colIt == colItEnd)
				continue;

			typename InMatrixDeriv::RowIterator o = out.writeLine(rowIt.index()); // we store the constraint number
			for (; colIt != colItEnd; ++colIt) {
				const std::size_t childIndex = colIt.index();
				if (childIndex >= m_matOfCoeffs.size()) {
					msg_error() << "applyJT: constraint on output point " << childIndex << ", but there are only "
								<< m_matOfCoeffs.size() << " output points.";
					continue;
				}
				const OutDeriv f_It = colIt.val();
				for (std::size_t order = 0; order < numDofs; order++) {
					InDeriv f;
					f = m_matOfCoeffs[childIndex][order] * f_It;
					o.addCol(order, f);
				}
			}
		}

		dOut.endEdit();
	}

} // namespace Cosserat::mapping
