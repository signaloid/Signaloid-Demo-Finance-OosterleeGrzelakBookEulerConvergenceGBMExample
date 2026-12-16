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

/**
 *	@brief	Calculate the final price of an asset for each of
 *		`numberOfMonteCarloIterations` independent Euler-discretised
 *		geometric Brownian motion paths, with one independent sample path
 *		per Monte Carlo iteration.
 *
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	numberOfSteps			: Number of time steps that will be simulated per path.
 *	@param	periodicVolatility		: Volatility of the asset's returns.
 *	@param	maturityTime			: Time to maturity over which each path is simulated.
 *	@param	riskFreeRate			: Risk-free interest rate used as the asset's drift.
 *	@param	initialPortfolioValue		: Asset price at the start of each path.
 *	@param	monteCarloOutputSamples		: A pointer to an array where samples for each different path are stored.
 *	@return	double				: Returns the last element of `monteCarloOutputSamples`.
 */
double
eulerConvergenceGBMMonteCarlo(
	size_t      numberOfMonteCarloIterations,
	size_t      numberOfSteps,
	double      periodicVolatility,
	double      maturityTime,
	double      riskFreeRate,
	double      initialPortfolioValue,
	double *    monteCarloOutputSamples);

/**
 *	@brief	Calculate the discounted call option payoff for each Monte Carlo
 *		sample as `fmax(stockPriceAtMaturity - strikePrice, 0) *
 *		zeroCouponValue` and write the result into `payoffs`. `payoffs`
 *		and `stockPricesAtMaturity` may alias for in-place computation.
 *		If `payoffs` is `NULL`, the array is not written but the function
 *		still returns the last sample's discounted payoff.
 *
 *	@param	payoffs				: Output array of discounted payoffs (length `numberOfMonteCarloIterations`), or `NULL` to skip writing.
 *	@param	stockPricesAtMaturity		: Input array of stock prices at maturity.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo samples.
 *	@param	strikePrice			: The strike price of the asset.
 *	@param	zeroCouponValue			: Discount factor applied to each payoff.
 *	@return double				: Returns the discounted payoff for the last sample.
 */
double
callOptionPayoffMonteCarlo(
	double *        payoffs,
	const double *  stockPricesAtMaturity,
	size_t          numberOfMonteCarloIterations,
	double          strikePrice,
	double          zeroCouponValue);

/**
 *	@brief	Calculate the discounted put option payoff for each Monte Carlo
 *		sample as `fmax(strikePrice - stockPriceAtMaturity, 0) *
 *		zeroCouponValue` and write the result into `payoffs`. `payoffs`
 *		and `stockPricesAtMaturity` may alias for in-place computation.
 *		If `payoffs` is `NULL`, the array is not written but the function
 *		still returns the last sample's discounted payoff.
 *
 *	@param	payoffs				: Output array of discounted payoffs (length `numberOfMonteCarloIterations`), or `NULL` to skip writing.
 *	@param	stockPricesAtMaturity		: Input array of stock prices at maturity.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo samples.
 *	@param	strikePrice			: The strike price of the asset.
 *	@param	zeroCouponValue			: Discount factor applied to each payoff.
 *	@return double				: Returns the discounted payoff for the last sample.
 */
double
putOptionPayoffMonteCarlo(
	double *        payoffs,
	const double *  stockPricesAtMaturity,
	size_t          numberOfMonteCarloIterations,
	double          strikePrice,
	double          zeroCouponValue);
