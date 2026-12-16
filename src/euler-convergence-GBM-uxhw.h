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
 *	@brief	Calculate and return the distribution of the asset price at the end
 *		of an Euler-discretised geometric Brownian motion path, using UxHw
 *		distributional arithmetic. The implementation is an adaptation of
 *		the original Python Code in C.
 *		https://github.com/LechGrzelak/QuantFinanceBook/blob/master/PythonCodes/Chapter%2009/Fig09_07.py#L22
 *
 *	@param	numberOfSteps		: Number of time steps that will be simulated.
 *	@param	periodicVolatility	: Volatility of the asset's returns.
 *	@param	maturityTime		: Time to maturity over which the path is simulated.
 *	@param	riskFreeRate		: Risk-free interest rate used as the asset's drift.
 *	@param	initialPortfolioValue	: Asset price at the start of the path.
 *	@return	double			: Returns the distribution of the asset price at the end of the path.
 */
double
eulerConvergenceGBMUxHw(
	size_t  numberOfSteps,
	double  periodicVolatility,
	double  maturityTime,
	double  riskFreeRate,
	double  initialPortfolioValue);

/**
 *	@brief	Calculate the discounted call option payoff using UxHw
 *		distributional arithmetic. The truncated mixture payoff is
 *		multiplied by `zeroCouponValue` (the present value of a zero-coupon
 *		bond) before being returned.
 *
 *	@param	stockPriceAtMaturity	: The stock price at maturity of the asset.
 *	@param	strikePrice		: The strike price of the asset.
 *	@param	zeroCouponValue		: Discount factor applied to the payoff.
 *	@return double			: Returns the discounted call option payoff.
 */
double
callOptionPayoffUxHw(double stockPriceAtMaturity, double strikePrice, double zeroCouponValue);

/**
 *	@brief	Calculate the discounted put option payoff using UxHw
 *		distributional arithmetic. The truncated mixture payoff is
 *		multiplied by `zeroCouponValue` (the present value of a zero-coupon
 *		bond) before being returned.
 *
 *	@param	stockPriceAtMaturity	: The stock price at maturity of the asset.
 *	@param	strikePrice		: The strike price of the asset.
 *	@param	zeroCouponValue		: Discount factor applied to the payoff.
 *	@return double			: Returns the discounted put option payoff.
 */
double
putOptionPayoffUxHw(double stockPriceAtMaturity, double strikePrice, double zeroCouponValue);
