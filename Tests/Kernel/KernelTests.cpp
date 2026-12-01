#include "SPlisHSPlasH/Common.h"

// Let Catch provide main():
#define CATCH_CONFIG_MAIN

#include "catch.hpp"
#include "SPlisHSPlasH/SPHKernels.h"

INIT_LOGGING

using namespace SPH;

#ifdef USE_DOUBLE
	double eps = 1.0e-5;
#else
	float eps = 1.0e-4f;
#endif 

TEMPLATE_TEST_CASE("3D kernel is normalized, positive", "", CubicKernel, Poly6Kernel, SpikyKernel, WendlandQuinticC2Kernel, PrecomputedKernel<CubicKernel>)
{
	const Real supportRadius = static_cast<Real>(4.0*0.025);
	TestType::setRadius(supportRadius);
	const unsigned int numberOfSteps = 50;
	const Real stepSize = static_cast<Real>(2.0)*supportRadius / (Real)(numberOfSteps - 1);
	Vector3r xi;
	xi.setZero();
	Real sum = 0.0;
	Vector3r sumV = Vector3r::Zero();
	bool positive = true;
	Real V = pow(stepSize, 3);
	for (unsigned int i = 0; i < numberOfSteps; i++)
	{
		for (unsigned int j = 0; j < numberOfSteps; j++)
		{
			for (unsigned int k = 0; k < numberOfSteps; k++)
			{
				const Vector3r xj(-supportRadius + i*stepSize, -supportRadius + j*stepSize, -supportRadius + k*stepSize);
				const Real W = TestType::W(xi - xj);
				sum += W *V;
				sumV += TestType::gradW(xi - xj) * V;
				if (W < -eps)
					positive = false;
			}
		}
	}
	REQUIRE(fabs(sum - 1.0) < eps);
	REQUIRE(sumV.norm() < eps);
	REQUIRE(positive);
}

// Test the 3D kernel gradient for different kernels by
// comparing against the finite difference approximation of the gradient. 
// The test checks that the computed gradient is close to the finite difference 
// approximation within a specified tolerance.
TEMPLATE_TEST_CASE("3D kernel gradient", "", CubicKernel, Poly6Kernel, SpikyKernel, WendlandQuinticC2Kernel)
{
	const Real supportRadius = static_cast<Real>(4.0 * 0.025);
	TestType::setRadius(supportRadius);
	const unsigned int numberOfSteps = 50;
	const Real stepSize = static_cast<Real>(2.0) * supportRadius / (Real)(numberOfSteps - 1);
	Vector3r xi;
	xi.setZero();
	Real sum = 0.0;
	Vector3r sumV = Vector3r::Zero();
	Real V = pow(stepSize, 3);
	bool chk = true;
	for (unsigned int i = 0; i < numberOfSteps; i++)
	{
		for (unsigned int j = 0; j < numberOfSteps; j++)
		{
			for (unsigned int k = 0; k < numberOfSteps; k++)
			{
				const Vector3r xj(-supportRadius + i * stepSize, -supportRadius + j * stepSize, -supportRadius + k * stepSize);
				const Vector3r gradW = TestType::gradW(xi - xj);

				// Finite difference approximation of the gradient
				const Real eps = 1e-5;
				const Real W_plus_x = TestType::W(xi - xj + Vector3r((Real) eps, 0, 0));
				const Real W_minus_x = TestType::W(xi - xj - Vector3r((Real) eps, 0, 0));
				const Real W_plus_y = TestType::W(xi - xj + Vector3r(0, (Real) eps, 0));
				const Real W_minus_y = TestType::W(xi - xj - Vector3r(0, (Real) eps, 0));
				const Real W_plus_z = TestType::W(xi - xj + Vector3r(0, 0, (Real) eps));
				const Real W_minus_z = TestType::W(xi - xj - Vector3r(0, 0, (Real) eps));
				const Vector3r gradW_fd(
					(W_plus_x - W_minus_x) / (2.0 * eps), 
					(W_plus_y - W_minus_y) / (2.0 * eps), 
					(W_plus_z - W_minus_z) / (2.0 * eps));

				// Check if the computed gradient is close to the finite difference approximation
				const Real normalizationFactor = std::max(gradW.norm() + gradW_fd.norm(), static_cast<Real>(1e-6));
				if ((gradW - gradW_fd).norm() / normalizationFactor > 5e-3)
				{
					chk = false;
					break;
				}
			}
		}
	}
	REQUIRE(chk);
}

TEMPLATE_TEST_CASE("2D Kernel is normalized, positive", "", CubicKernel, WendlandQuinticC2Kernel, PrecomputedKernel<CubicKernel>)
{
	const Real supportRadius = static_cast<Real>(4.0*0.025);
	TestType::setRadius(supportRadius, true);
	const unsigned int numberOfSteps = 50;
	const Real stepSize = static_cast<Real>(2.0)*supportRadius / (Real)(numberOfSteps - 1);
	Vector3r xi;
	xi.setZero();
	Real sum = 0.0;
	Vector3r sumV = Vector3r::Zero();
	bool positive = true;
	Real V = pow(stepSize, 2);
	for (unsigned int i = 0; i < numberOfSteps; i++)
	{
		for (unsigned int j = 0; j < numberOfSteps; j++)
		{
			const Vector3r xj(-supportRadius + i*stepSize, -supportRadius + j*stepSize, 0.0);
			const Real W = TestType::W(xi - xj);
			sum += W * V;
			sumV += TestType::gradW(xi - xj) * V;
			if (W < -eps)
				positive = false;
		}
	}
	REQUIRE(fabs(sum - 1.0) < eps);
	REQUIRE(sumV.norm() < eps);
	REQUIRE(positive);
}

#ifdef USE_AVX

TEMPLATE_TEST_CASE("AVX Kernel is normalized", "", CubicKernel_AVX, Poly6Kernel_AVX, SpikyKernel_AVX, WendlandQuinticC2Kernel_AVX)
{
	const Real supportRadius = static_cast<Real>(4.0*0.025);
	TestType::setRadius(supportRadius);
	const unsigned int numberOfSteps = 50;
	const Real stepSize = static_cast<Real>(2.0)*supportRadius / (Real)(numberOfSteps - 1);
	Vector3f8 xi_avx;
	xi_avx.setZero();
	Scalarf8 sum(0.0);
	Vector3f8 sumV;
	sumV.setZero();

 	for (unsigned int i = 0; i < numberOfSteps; i++)
 	{
 		for (unsigned int j = 0; j < numberOfSteps; j++)
 		{
 			for (unsigned int k = 0; k < numberOfSteps; k += 8)
 			{
 				const unsigned int count = std::min(numberOfSteps - k, 8u);
 				const Scalarf8 V = convert_zero(stepSize*stepSize*stepSize, count);
 				Vector3r xj[8];
 				for (unsigned int l = 0; l < 8; l++)
 				{
 					if (l < count)
 						xj[l] = Vector3r(-supportRadius + i * stepSize, -supportRadius + j * stepSize, -supportRadius + (k+l) * stepSize);
 					else
 						xj[l].setZero();
  				}
 				Vector3f8 xj_avx(xj);
 				const Scalarf8 W = TestType::W(xi_avx - xj_avx);
 				sum += W * V;
				sumV += TestType::gradW(xi_avx - xj_avx) * V;
 			}
 		}
 	}
	Real res = sum.reduce();
	Vector3r res2;
	res2[0] = sumV.x().reduce();
	res2[1] = sumV.y().reduce();
	res2[2] = sumV.z().reduce();
	REQUIRE(fabs(res - 1.0) < eps);
	REQUIRE(res2.norm() < eps);
}

TEMPLATE_TEST_CASE("AVX Kernel is compared with corresponding kernel", "", 
	(std::pair<CubicKernel, CubicKernel_AVX>),
	(std::pair<Poly6Kernel, Poly6Kernel_AVX>),
	(std::pair<SpikyKernel, SpikyKernel_AVX>),
	(std::pair<WendlandQuinticC2Kernel, WendlandQuinticC2Kernel_AVX>))
{
	using Kernel = typename TestType::first_type;
	using Kernel_AVX = typename TestType::second_type;

	const Real supportRadius = static_cast<Real>(4.0*0.025);
	Kernel::setRadius(supportRadius, false);
	Kernel_AVX::setRadius(supportRadius, false);
	const unsigned int numberOfSteps = 50;
	const Real stepSize = static_cast<Real>(2.0)*supportRadius / (Real)(numberOfSteps - 1);

	bool chk = true;
	bool chk2 = true;
	for (unsigned int i = 0; i < numberOfSteps; i++)
	{
		for (unsigned int j = 0; j < numberOfSteps; j++)
		{
			for (unsigned int k = 0; k < numberOfSteps; k += 8)
			{
				const unsigned int count = std::min(numberOfSteps - k, 8u);
				Vector3r xj[8];
				for (unsigned int l = 0; l < 8; l++)
				{
					if (l < count)
						xj[l] = Vector3r(-supportRadius + i * stepSize, -supportRadius + j * stepSize, -supportRadius + (k + l) * stepSize);
					else
						xj[l].setZero();
				}
				Vector3f8 xj_avx(xj);
				const Scalarf8 W = Kernel_AVX::W(xj_avx);

				// Kernel
				Real W_values[8];
				W.store(W_values);
				for (unsigned int l = 0; l < count; l++)
				{
					if (fabs(W_values[l] - Kernel::W(xj[l])) / Kernel::W_zero() > 1.0e-6)		// normalized with W_zero()
					{
						chk = false;
						//std::cout << fabs(W_values[l] - Kernel::W(xj[l])) << "\n";
					}
				}

				// Gradient of kernel
				const Vector3f8 gradW = Kernel_AVX::gradW(xj_avx);
				Vector3r gradW_values[8];
				gradW.store(gradW_values);
				for (unsigned int l = 0; l < count; l++)
				{
					Vector3r gradW_ = Kernel::gradW(xj[l]);
					if ((gradW_values[l] - gradW_).norm() / Kernel::W_zero() > 1.0e-4)		// normalized with W_zero()
					{
						chk2 = false;
						//std::cout << (gradW_values[l] - gradW_).norm()  << "\n";
					}
				}
			}
		}
	}

	// small steps
	bool chk3 = true;
	bool chk4 = true;
	const Real width = static_cast<Real>(1e-5);
	const unsigned int numberOfSteps2 = 200;
	const Real stepSize2 = width / (Real)(numberOfSteps2 - 1);
	for (unsigned int k = 0; k < numberOfSteps2; k += 8)
	{
		const unsigned int count = std::min(numberOfSteps2 - k, 8u);
		Vector3r xj[8];
		for (unsigned int l = 0; l < 8; l++)
		{
			if (l < count)
				xj[l] = Vector3r(0.0, 0.0, -width + (k + l) * stepSize2);
			else
				xj[l].setZero();
		}
		Vector3f8 xj_avx(xj);
		const Scalarf8 W = Kernel_AVX::W(xj_avx);

		// Kernel
		Real W_values[8];
		W.store(W_values);
		for (unsigned int l = 0; l < count; l++)
		{
			if (fabs(W_values[l] - Kernel::W(xj[l])) / Kernel::W_zero() > 1.0e-6)		// normalized with W_zero()
			{
				chk3 = false;
				//std::cout << fabs(W_values[l] - Kernel::W(xj[l])) << "\n";
			}
		}

		// Gradient of kernel
		const Vector3f8 gradW = Kernel_AVX::gradW(xj_avx);
		Vector3r gradW_values[8];
		gradW.store(gradW_values);
		for (unsigned int l = 0; l < count; l++)
		{
			Vector3r gradW_ = Kernel::gradW(xj[l]);
			if ((gradW_values[l] - gradW_).norm() / Kernel::W_zero() > 2.0e-5)		// normalized with W_zero()
			{
				chk4 = false;
				//std::cout << (gradW_values[l] - gradW_).norm() << "\n";
			}
		}
	}
	REQUIRE(chk);
	REQUIRE(chk2);
	REQUIRE(chk3);
	REQUIRE(chk4);
}

#endif