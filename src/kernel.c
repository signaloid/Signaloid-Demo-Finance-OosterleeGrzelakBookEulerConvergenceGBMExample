/*
 *	Copyright (c) 2024-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#include <stddef.h>
#include <stdbool.h>
#include <float.h>
#include <math.h>
#include <uxhw.h>
#include "kernel.h"
#include "euler-convergence-GBM-uxhw.h"
#include "euler-convergence-GBM-monte-carlo.h"

double
eulerConvergenceGBMSinglePath(
	size_t  numberOfSteps,
	double  periodicVolatility,
	double  maturityTime,
	double  riskFreeRate,
	double  initialPortfolioValue)
{
	double  dt;
	double  sqrtDt;
	double  Z;
	double  S1;
	double  S1Candidate;
	double  S1PositiveFraction;

	/*
	 *	Guard against a zero step count, which would otherwise produce a
	 *	non-finite `dt` and propagate inf/NaN through the path.
	 */
	if (numberOfSteps == 0)
	{
		numberOfSteps = 1;
	}

	dt      = maturityTime / numberOfSteps;
	sqrtDt  = pow(dt, 0.5);
	S1      = initialPortfolioValue;

	for (size_t ii = 0; ii < numberOfSteps; ii++)
	{
		/*
		 *	Standard normal white noise for Brownian motion increment.
		 *	The function UxHwDoubleGaussDist() returns a `double` that also has
		 *	associated with it a complete probability distribution.
		 */
		Z           = UxHwDoubleGaussDist(0.0, 1.0);
		S1Candidate = S1 + riskFreeRate * S1 * dt + periodicVolatility * S1 * sqrtDt * Z;

		/*
		 *	The Euler-Maruyama update above has no floor at zero: for a large
		 *	step (as used by the 1-step option-pricing paths, where
		 *	`dt == maturityTime`) `S1Candidate` can go negative, which is
		 *	unphysical for an asset price. We apply the standard remedy of
		 *	absorption at zero.
		 *
		 *	`S1Candidate` is a full distribution (not a scalar) under UxHw, so a
		 *	plain `fmax()` is not the right tool here: comparisons and branches
		 *	on a distributional value do not do what a scalar `fmax()` would.
		 *	Instead we reuse the truncate-and-mix pattern already used by the
		 *	payoff functions below to compute `max(x, 0)` on a distribution:
		 *	split off the fraction of the support that is already >= 0,
		 *	truncate to that support, and mix it with a point mass at 0
		 *	weighted by the remaining fraction. Written as a negated `>` so
		 *	that a NaN `S1PositiveFraction` also takes the zero branch rather
		 *	than falling through.
		 */
		S1PositiveFraction = UxHwDoubleProbabilityGT(S1Candidate, 0.0);

		if (!(S1PositiveFraction > 0.0))
		{
			S1Candidate = 0.0;
		}
		else
		{
			S1Candidate = UxHwDoubleMixture(
				UxHwDoubleLimitDistributionSupport(S1Candidate, 0.0, DBL_MAX),
				0.0,
				S1PositiveFraction
			);
		}

		S1 = UxHwDoubleGetIndependentCopy(S1Candidate);
	}

	return S1;
}

/*
 *	Translate the user-selected reporting frequency into a count of simulation
 *	time steps over the given maturity time.
 */
static size_t
numberOfStepsForFrequency(const KernelParameters * parameters)
{
	double  stepsPerYear;
	double  steps;

	if (parameters->frequencyIndex == kEulerConvergenceGBMConfigFrequencyIndexDays)
	{
		stepsPerYear = (double) kEulerConvergenceGBMConfigFrequencyDays;
	}
	else if (parameters->frequencyIndex == kEulerConvergenceGBMConfigFrequencyIndexMonths)
	{
		stepsPerYear = (double) kEulerConvergenceGBMConfigFrequencyMonths;
	}
	else
	{
		stepsPerYear = (double) kEulerConvergenceGBMConfigFrequencyYears;
	}

	/*
	 *	`maturityTime` is in years and is routinely fractional (the no-OS
	 *	build uses 2/252). Convert to an integer only after multiplying by
	 *	the step frequency, otherwise every sub-year maturity truncates to
	 *	zero steps. Round rather than truncate the product as well: a whole
	 *	number of steps can still land just below the integer in binary
	 *	floating point, so truncation would silently drop a step. For
	 *	example, a 4037-day maturity computes as 4036.9999999999995.
	 */
	steps = round(parameters->maturityTime * stepsPerYear);

	/*
	 *	Written as a negated `>=` so that a NaN maturity time also falls
	 *	through to the single-step floor below.
	 */
	if (!(steps >= 1.0))
	{
		steps = 1.0;
	}

	return (size_t) steps;
}

/*
 *	Present value of a zero-coupon bond over the contract's lifetime; used as
 *	the discount factor on option payoffs. Under risk-neutral valuation this
 *	must use the same risk-free rate that drives the asset drift in
 *	`eulerConvergenceGBMSinglePath()`, i.e. `parameters->riskFreeRate`.
 */
static double
zeroCouponDiscount(const KernelParameters * parameters)
{
	return exp(
		-parameters->riskFreeRate
		* (parameters->maturityTime - kEulerConvergenceGBMConfigDefaultStartDate)
	);
}

double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	double  result = 0.0;
	double  priceAtPathEnd;
	double  zeroCouponValue;
	size_t  numberOfSteps;
	bool    calculateAllOutputs;

	calculateAllOutputs = (outputSelect == kOutputVariableIndexMax);
	numberOfSteps       = numberOfStepsForFrequency(parameters);
	zeroCouponValue     = zeroCouponDiscount(parameters);

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexPriceAtBrownianPathEnd)
	{
		priceAtPathEnd = eulerConvergenceGBMUxHw(
			numberOfSteps,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue
		);
		monteCarloOutputSamples[0] = priceAtPathEnd;

		result = outputVariables[kOutputVariableIndexPriceAtBrownianPathEnd] = priceAtPathEnd;
	}

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexCallOptionPrice)
	{
		/*
		 *	For option pricing we make the number of steps equal to 1.
		 */
		double payoff;

		priceAtPathEnd = eulerConvergenceGBMUxHw(
			1 /* numberOfSteps */,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue
		);
		payoff = callOptionPayoffUxHw(priceAtPathEnd, parameters->strikePrice, zeroCouponValue);

		if (outputSelect == kOutputVariableIndexCallOptionPrice)
		{
			monteCarloOutputSamples[0] = payoff;
		}

		result = outputVariables[kOutputVariableIndexCallOptionPrice] = payoff;
	}

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexPutOptionPrice)
	{
		/*
		 *	For option pricing we make the number of steps equal to 1.
		 */
		double payoff;

		priceAtPathEnd = eulerConvergenceGBMUxHw(
			1 /* numberOfSteps */,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue
		);
		payoff = putOptionPayoffUxHw(priceAtPathEnd, parameters->strikePrice, zeroCouponValue);

		if (outputSelect == kOutputVariableIndexPutOptionPrice)
		{
			monteCarloOutputSamples[0] = payoff;
		}

		result = outputVariables[kOutputVariableIndexPutOptionPrice] = payoff;
	}

	return result;
}

double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	double  result = 0.0;
	double  zeroCouponValue;
	size_t  numberOfSteps;
	bool    calculateAllOutputs;

	calculateAllOutputs = (outputSelect == kOutputVariableIndexMax);
	numberOfSteps       = numberOfStepsForFrequency(parameters);
	zeroCouponValue     = zeroCouponDiscount(parameters);

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexPriceAtBrownianPathEnd)
	{
		double priceAtPathEnd = eulerConvergenceGBMMonteCarlo(
			numberOfMonteCarloIterations,
			numberOfSteps,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue,
			monteCarloOutputSamples
		);

		result = outputVariables[kOutputVariableIndexPriceAtBrownianPathEnd] = priceAtPathEnd;
	}

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexCallOptionPrice)
	{
		/*
		 *	For option pricing we make the number of steps equal to 1. First,
		 *	calculate the prices at the end of the path, then overwrite
		 *	`monteCarloOutputSamples` in-place with the discounted payoffs.
		 */
		double payoff;

		eulerConvergenceGBMMonteCarlo(
			numberOfMonteCarloIterations,
			1 /* numberOfSteps */,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue,
			monteCarloOutputSamples
		);
		payoff = callOptionPayoffMonteCarlo(
			monteCarloOutputSamples,
			monteCarloOutputSamples,
			numberOfMonteCarloIterations,
			parameters->strikePrice,
			zeroCouponValue
		);

		result = outputVariables[kOutputVariableIndexCallOptionPrice] = payoff;
	}

	if (calculateAllOutputs || outputSelect == kOutputVariableIndexPutOptionPrice)
	{
		/*
		 *	For option pricing we make the number of steps equal to 1. First,
		 *	calculate the prices at the end of the path, then overwrite
		 *	`monteCarloOutputSamples` in-place with the discounted payoffs.
		 */
		double payoff;

		eulerConvergenceGBMMonteCarlo(
			numberOfMonteCarloIterations,
			1 /* numberOfSteps */,
			parameters->periodicVolatility,
			parameters->maturityTime,
			parameters->riskFreeRate,
			parameters->initialPortfolioValue,
			monteCarloOutputSamples
		);
		payoff = putOptionPayoffMonteCarlo(
			monteCarloOutputSamples,
			monteCarloOutputSamples,
			numberOfMonteCarloIterations,
			parameters->strikePrice,
			zeroCouponValue
		);

		result = outputVariables[kOutputVariableIndexPutOptionPrice] = payoff;
	}

	return result;
}
