#pragma once

/**
 * @file TwoNodeElement.h
 * @brief What the mappings from nodal poses to element strains share.
 *
 * Used by Frames2StrainCosseratMapping (constant strain, β = 0) and LinearStrainElementMapping
 * (linear strain). Both evaluate liegroups/LinearStrainElement.h, whose Jacobians are expressed in
 * the body frame of each node; TwoNodeElement turns them into products with SOFA world-frame
 * velocities and forces.
 */

#include <Cosserat/mapping/SofaLieGroupsUtils.h>
#include <liegroups/LinearStrainElement.h>
#include <sofa/type/Vec.h>

#include <Eigen/Dense>

namespace Cosserat::mapping {

	/// Components of a SOFA vector or rigid derivative of size 6 at most, padded with zeros.
	template<class T>
	[[nodiscard]] inline Eigen::Matrix<double, 6, 1> toVec6(const T &v) {
		static_assert(T::total_size <= 6, "toVec6: at most 6 components");
		Eigen::Matrix<double, 6, 1> e = Eigen::Matrix<double, 6, 1>::Zero();
		for (int k = 0; k < static_cast<int>(T::total_size); ++k)
			e[k] = v[k];
		return e;
	}

	/// Writes the first components of x into a SOFA vector or rigid derivative of size 6 at most.
	/// With a Vec3 strain, only the angular part [κ] is kept.
	template<class T>
	inline void fromVec6(const Eigen::Matrix<double, 6, 1> &x, T &v) {
		static_assert(T::total_size <= 6, "fromVec6: at most 6 components");
		for (int k = 0; k < static_cast<int>(T::total_size); ++k)
			v[k] = x[k];
	}

	/**
	 * @brief Linearisation of a rod element joining two Rigid3 nodes a and b.
	 *
	 * Ja and Jb map the SOFA world-frame velocity [v ; ω] of each node to the rate of the element
	 * strain: J_a = J₁ P(R_a)ᵀ and J_b = J₂ P(R_b)ᵀ, with P(R) = [[0 R],[R 0]] and J₁, J₂ the body
	 * Jacobians of LinearStrainElement.
	 */
	struct TwoNodeElement {
		using Kernel = sofa::component::cosserat::liegroups::LinearStrainElement<double>;
		using Vec6 = Kernel::Vec6;
		using Mat6 = Kernel::Mat6;
		using Mat12 = Eigen::Matrix<double, 12, 12>;

		unsigned int a = 0;
		unsigned int b = 0;
		Mat6 Ja = Mat6::Zero();
		Mat6 Jb = Mat6::Zero();

		/// @param k kinematics of the element; Ra, Rb are the rotations of the nodes it was evaluated at.
		[[nodiscard]] static TwoNodeElement make(unsigned int a, unsigned int b, const Kernel::Kinematics &k,
												 const Eigen::Matrix3d &Ra, const Eigen::Matrix3d &Rb) {
			TwoNodeElement element;
			element.a = a;
			element.b = b;
			element.Ja = k.J1 * worldToBody(Ra);
			element.Jb = k.J2 * worldToBody(Rb);
			return element;
		}

		/// J_a v_a + J_b v_b
		template<class VecDeriv>
		[[nodiscard]] Vec6 strainRate(const VecDeriv &velocities) const {
			return Ja * toVec6(velocities[a]) + Jb * toVec6(velocities[b]);
		}

		/// f_a += J_aᵀ λ and f_b += J_bᵀ λ
		template<class VecDeriv>
		void addForces(const Vec6 &lambda, VecDeriv &forces) const {
			const Vec6 fa = Ja.transpose() * lambda;
			const Vec6 fb = Jb.transpose() * lambda;
			for (int k = 0; k < 6; ++k) {
				forces[a][k] += fa[k];
				forces[b][k] += fb[k];
			}
		}

		/// Adds J_aᵀ λ and J_bᵀ λ to the columns a and b of a constraint row.
		template<class RowIterator>
		void addConstraint(const Vec6 &lambda, RowIterator &row) const {
			sofa::type::Vec<6, SReal> fa, fb;
			fromVec6(Ja.transpose() * lambda, fa);
			fromVec6(Jb.transpose() * lambda, fb);
			row.addCol(a, fa);
			row.addCol(b, fb);
		}

		/**
		 * @brief Geometric stiffness of a constant strain element (β = 0): the symmetric part of the
		 * derivative of the forces [f_a ; f_b] = [J_aᵀ λ ; J_bᵀ λ] with respect to the SOFA world-frame
		 * displacements [v_a ; ω_a ; v_b ; ω_b] of the nodes, at constant λ.
		 *
		 * With Ω = log(g_a⁻¹ g_b), h the length of the element and r = p_b − p_a, the forces are
		 *     f_b = [F ; M] = P(R_b) Jr⁻ᵀ(Ω) λ/h   and   f_a = −[F ; M + r × F] .
		 * Three things vary: Jr⁻ᵀ(Ω), the rotation R_b and the lever arm r.
		 *
		 * Rotations do not commute, so the derivative is not symmetric: its skew part is ½[m]× on the
		 * rotations of each node, m being the torque applied to that node. These torques add up to zero at an
		 * equilibrium without external torque, where the symmetric part is therefore the exact tangent.
		 */
		[[nodiscard]] Mat12 geometricStiffness(const Vec6 &lambda, const Vec6 &omega, double length,
											   const Eigen::Matrix3d &Rb, const Eigen::Vector3d &r) const {
			using SO3 = Kernel::SE3Type::SO3Type;
			const Eigen::Matrix3d F = SO3::hat(Eigen::Vector3d(Jb.leftCols<3>().transpose() * lambda));
			const Eigen::Matrix3d M = SO3::hat(Eigen::Vector3d(Jb.rightCols<3>().transpose() * lambda));

			// δΩ = h (J_a v_a + J_b v_b)
			Eigen::Matrix<double, 6, 12> J;
			J << Ja, Jb;
			const Mat6 dJrInvT = Kernel::rightJacobianInverseTransposeDerivative(omega, lambda / length);
			Eigen::Matrix<double, 6, 12> dfb = worldToBody(Rb).transpose() * dJrInvT * (length * J);
			// ω_b × F and ω_b × M
			dfb.block<3, 3>(0, 9) -= F;
			dfb.block<3, 3>(3, 9) -= M;

			Mat12 K;
			K.bottomRows<6>() = dfb;
			K.topRows<6>() = -dfb;
			// −δ(r × F)
			K.middleRows<3>(3) -= SO3::hat(r) * dfb.topRows<3>();
			K.block<3, 3>(3, 0) -= F;
			K.block<3, 3>(3, 6) += F;
			return 0.5 * (K + K.transpose());
		}

	private:
		/// P(R)ᵀ: world velocity [v ; ω] -> body twist [ω_b ; v_b].
		[[nodiscard]] static Mat6 worldToBody(const Eigen::Matrix3d &R) {
			Mat6 P = Mat6::Zero();
			P.template block<3, 3>(0, 3) = R.transpose();
			P.template block<3, 3>(3, 0) = R.transpose();
			return P;
		}
	};

} // namespace Cosserat::mapping
