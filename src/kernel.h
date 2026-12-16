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

#pragma once

#include <stdlib.h>
typedef enum
{
	kOutputVariableIndexPriceAtBrownianPathEnd  = 0,
	kOutputVariableIndexCallOptionPrice         = 1,
	kOutputVariableIndexPutOptionPrice          = 2,
	kOutputVariableIndexMax,
} OutputVariableIndex;

typedef enum
{
	kEulerConvergenceGBMConfigFrequencyIndexDays    = 0,
	kEulerConvergenceGBMConfigFrequencyIndexMonths  = 1,
	kEulerConvergenceGBMConfigFrequencyIndexYears   = 2,
	kEulerConvergenceGBMConfigFrequencyIndexMax,
} EulerConvergenceGBMConfigFrequencyIndex;

typedef enum
{
	kEulerConvergenceGBMConfigFrequencyDays     = 252,
	kEulerConvergenceGBMConfigFrequencyMonths   = 12,
	kEulerConvergenceGBMConfigFrequencyYears    = 1,
} EulerConvergenceGBMConfigFrequency;

#define kEulerConvergenceGBMConfigDefaultStartDate (0.0)

/**
 *	@brief	Model parameters consumed by the kernels. The command-line
 *		parser fills these in directly, so the kernels do not depend
 *		on the demo's command-line handling.
 */
typedef struct
{
	double          riskFreeRate;
	unsigned int    frequencyIndex;
	double          initialPortfolioValue;
	double          periodicVolatility;
	double          strikePrice;
	double          maturityTime;
} KernelParameters;

/**
 *	@brief	Simulate a single Euler-discretised geometric Brownian motion path
 *		of `numberOfSteps` steps over `[0, maturityTime]` and return the
 *		asset price at the end of the path. The white-noise
 *		increment uses `UxHwDoubleGaussDist`: in UxHw mode this returns the
 *		full standard normal distribution, yielding a distributional price
 *		at the end of the path; in Monte Carlo mode it returns a single
 *		sample, yielding one Monte Carlo sample price.
 *
 *	@param	numberOfSteps		: Number of time steps to simulate.
 *	@param	periodicVolatility	: Volatility of the asset's returns.
 *	@param	maturityTime		: Time to maturity over which the path is simulated.
 *	@param	riskFreeRate		: Risk-free interest rate used as the asset's drift.
 *	@param	initialPortfolioValue	: Asset price at the start of the path.
 *	@return	double			: Returns the Euler-discretised asset price at the end of the path.
 */
double
eulerConvergenceGBMSinglePath(
	size_t  numberOfSteps,
	double  periodicVolatility,
	double  maturityTime,
	double  riskFreeRate,
	double  initialPortfolioValue);

/**
 *	@brief	UxHw-mode calculation kernel. Computes the selected output(s) using
 *		distributional arithmetic on a single path. Writes per-output
 *		results into `outputVariables` and the single distributional price
 *		or payoff into `monteCarloOutputSamples[0]`.
 *
 *	@param	parameters		: The model parameters.
 *	@param	outputSelect		: Which output to compute, or `kOutputVariableIndexMax` for all.
 *	@param	outputVariables		: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Single-element array for the distributional result.
 *	@return	double			: Returns the value of the selected output (or the put option payoff when all outputs are selected).
 */
double
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Monte Carlo calculation kernel. Runs
 *		`numberOfMonteCarloIterations` independent paths
 *		into `monteCarloOutputSamples` and computes the selected output over
 *		the sample array using `fmax`-based payoff math (no UxHw
 *		distributional API). Writes the result into `outputVariables`.
 *
 *	@param	parameters			: The model parameters.
 *	@param	outputSelect			: Which output to compute, or `kOutputVariableIndexMax` for all.
 *	@param	numberOfMonteCarloIterations	: Number of independent paths to simulate.
 *	@param	outputVariables			: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 *	@return	double				: Returns the value of the selected output.
 */
double
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);
