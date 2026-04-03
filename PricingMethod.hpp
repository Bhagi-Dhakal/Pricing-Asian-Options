/*
  Filename   : PricingMethod.hpp
  Author     : Bhagi Dhakal
  Description: Contains methods to price vanilla and Asian options,
               using Black-Scholes, Binomial Tree, Monte Carlo.
*/

// Macro to prevent multiple inclusions
#pragma once

// System includes

#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>
#include <print>
#include <random>
#include <ranges>
#include <vector>

// Local includes

// Helper Constants
double PI = 3.14159265;

// Enum Types
enum class OptionType
{
    Call,
    Put
};
enum class AverageType
{
    Geometric,
    Arithmetic
};
enum class PayoffTypeOld
{
    Fixed,
    Floating
};
enum class PayoffType
{
    Price,
    Strike
};

struct OptionValues
{
    // Options Price
    double Price;

    // Options Greeks
    double Delta = 0.0;
    double Gamma = 0.0;
    double Theta = 0.0;
    double Vega = 0.0;
    double Rho = 0.0;
    double Phi = 0.0;
};

enum class ReturnValues
{
    // Just returns only the options price
    Price,

    // Also returns the Greeks
    Greeks
};

// Formatting option result for printing.
template <> struct std::formatter<OptionValues> : std::formatter<std::string>
{
    auto
    format (const OptionValues& Val, format_context& ctx) const
    {
        bool has_greeks = (Val.Delta != 0.0f);

        if (has_greeks)
        {
            return std::format_to (ctx.out (),
                                   "Price: {:.5f}\n"
                                   "Delta: {:.5f} (per 1 doller move in S)\n"
                                   "Gamma: {:.5f} (per 1 doller)\n"
                                   "Theta: {:.5f} (per day)\n"
                                   "Vega:  {:.5f} (per 1%% sigma)\n"
                                   "Rho:   {:.5f} (per 1%% rate)\n"
                                   "Phi:   {:.5f} (per 1%% dividend rate)",
                                   Val.Price, Val.Delta, Val.Gamma, Val.Theta,
                                   Val.Vega, Val.Rho, Val.Phi);
        }

        return std::format_to (ctx.out (), "Price: {:.5f}", Val.Price);
    };
};

// Helper Methods

// Return the standard normal CDF of input x
double
NormalCDF (double x)
{
    return 0.5 * erfc (-x / sqrt (2));
}

// Return the standard normal PDF of input x
double
NormalPDF (double x)
{
    return (1 / (sqrt (2 * PI))) * exp (-0.5 * pow (x, 2));
}

// Returns the log of n chose k
double
LogCombination (int n, int k)
{
    return lgamma (n + 1) - lgamma (k + 1) - lgamma (n - k + 1);
}

/* Convers to string to binary, strings of 1's and 0's */
std::string
toBinaryString (int k, int steps)
{
    std::string bits;
    bits.reserve (steps);

    for (int i = steps - 1; i >= 0; --i)
    {
        bits.push_back (((k >> i) & 1) ? '1' : '0');
    }
    return bits;
}

// Calculates Arithmetic Average of the given data
double
ArithmeticAverage (std::vector<double>& data)
{
    double sum =
        std::transform_reduce (data.begin (), data.end (), 0.0, std::plus<> (),
                               [] (double val) { return val; });

    return sum / data.size ();
}

// Calculates Geometric Average of the given data
double
GeometricAverage (std::vector<double>& data)
{
    // Using logs to prevent potential overflow
    double sum =
        std::transform_reduce (data.begin (), data.end (), 0.0, std::plus<> (),
                               [] (double val) { return log (val); });

    double average = exp (sum / data.size ());
    return average;
}

/************************************************************/
// Pricing methods vanilla options

/* Calculates options price using Black Scholes
    S: Ppot Price
    K: Strike Price
    R: Risk Free Intrest Rate
    Sigma: Volatility
    T: Expiry in years
    Delta: Continuous Dividend Rate
    OptionType: Put or Call
    t: The current time, t = 0.0 for now
    ReturnValues: To return just Price or Greeks
*/
OptionValues
BlackScholes (double S, double K, double r, double sigma, double T,
              double delta, OptionType option_type, double t,
              ReturnValues return_values)
{
    OptionValues result;

    double d1 = (log (S / K) + (r - delta + pow (sigma, 2) * 0.5) * (T - t)) /
                (sigma * sqrt (T - t));

    double d2 = (log (S / K) + (r - delta - pow (sigma, 2) * 0.5) * (T - t)) /
                (sigma * sqrt (T - t));

    result.Price =
        (option_type == OptionType::Call)
            ? S * exp (-delta * (T - t)) * NormalCDF (d1) -
                  K * exp (-r * (T - t)) * NormalCDF (d2) // Call
            : K * exp (-r * (T - t)) * NormalCDF (-d2) -
                  S * exp (-delta * (T - t)) * NormalCDF (-d1); // Put

    if (return_values == ReturnValues::Price)
    {
        return result;
    }

    // Calculate Delta:
    result.Delta = (option_type == OptionType::Call)
                       ? (exp (-delta * (T - t)) * NormalCDF (d1))    // Call
                       : (-exp (-delta * (T - t)) * NormalCDF (-d1)); // Put

    // Calculate Gamma:
    result.Gamma =
        (exp (-delta * (T - t)) * NormalPDF (d1) / (S * sigma * sqrt (T - t)));

    // Calculate Theta:
    double theta_for =
        (option_type == OptionType::Call)
            ? S * exp (-delta * (T - t)) *
                  ((delta * NormalCDF (d1) -
                    sigma * NormalPDF (d1) / (2 * sqrt (T - t))) -
                   r * K * exp (-r * (T - t)) * NormalCDF (d2)) // Call
            : r * K * exp (-r * (T - t)) * NormalCDF (-d2) -
                  S * exp (-delta * (T - t)) *
                      (delta * NormalCDF (-d1) +
                       sigma * NormalPDF (d1) / (2 * sqrt (T - t))); // Put
    std::println ("Theta Formula(Old): {}", theta_for);

    // Calculate Gamma:
    result.Theta = (option_type == OptionType::Call)
                       ? S * exp (-delta * (T - t)) *
                                 (-delta * NormalCDF (d1) +
                                  NormalPDF (d1) * d1 / (2 * (T - t))) +
                             K * exp (-r * (T - t)) *
                                 (r * NormalCDF (d2) -
                                  NormalPDF (d2) * d2 / (2 * (T - t))) // Call
                       : K * exp (-r * (T - t)) *
                                 (-r * NormalCDF (-d2) +
                                  NormalPDF (-d2) * -d2 / (2 * (T - t))) +
                             S * exp (-delta * (T - t)) *
                                 (delta * NormalCDF (-d1) -
                                  NormalPDF (-d1) * -d1 / (2 * (T - t))); // Put
    // Normalizing it
    result.Theta /= 365.0;

    // Calculate Vega:
    result.Vega = S * exp (-delta * (T - t)) * NormalPDF (d1) * sqrt (T - t);
    // Normalizing it
    result.Vega /= 100.0;

    // Calculate Rho:
    result.Rho =
        (option_type == OptionType::Call)
            ? K * (T - t) * exp (-r * (T - t)) * NormalCDF (d2)    // Call
            : -K * (T - t) * exp (-r * (T - t)) * NormalCDF (-d2); // Put
    // Normalizing it
    result.Rho /= 100.0;
    // Calculate Phi:
    if (delta != 0.0)
    {
        result.Phi =
            (option_type == OptionType::Call)
                ? -(T - t) * S * exp (-delta * (T - t)) * NormalCDF (d1) // Call
                : (T - t) * S * exp (-delta * (T - t)) * NormalCDF (-d1); // PUt
        // Normalizing it
        result.Phi /= 100.0;
    }
    else
        result.Phi = 0.0;

    return result;
}

/* Uses the Binomial Tree Model to calculate the price of the option.
    S :Spot Price
    K : Strike Price
    r : Risk Free Intrest Rate
    sigma : Volatility
    T:  Expiry in years
    Delta Continuous Dividend Rate
    type: Call or Put
    int steps: Amount of branches we are breaking into
    ReturnValues: To return just Price or Greeks
*/
OptionValues
VanillaOptionBinomialTreeModel (double S, double K, double r, double sigma,
                                double T, double delta, OptionType optionType,
                                int steps, ReturnValues returnType)
{
    OptionValues result;

    // Private method to calculate the payoff
    auto calculate_payoff = [&] (double Stock)
    {
        return (optionType == OptionType::Call) ? std::max (Stock - K, 0.0)
                                                : std::max (K - Stock, 0.0);
    };

    // steps = n
    double price = 0.0;
    double t = T / steps;
    double discount = exp (-r * T);
    double u = exp (sigma * sqrt (t));
    double d = exp (-sigma * sqrt (t));
    double pstar = (exp ((r - delta) * t) - d) / (u - d);

    for (int k = 0; k <= steps; ++k)
    {
        double probablity = exp (LogCombination (steps, k) + k * log (pstar) +
                                 (steps - k) * log (1.0 - pstar));
        double Stock = S * pow (u, k) * pow (d, steps - k);

        // Price of the current branch
        price += probablity * calculate_payoff (Stock);
    }
    price *= discount; // Applying discount
    result.Price = price;

    if (returnType == ReturnValues::Price)
    {
        return result;
    }

    // Calculate Delta
    double Su = S * u;
    double Sd = S * d;
    double Cu = VanillaOptionBinomialTreeModel (Su, K, r, sigma, T - t, delta,
                                                optionType, steps - 1,
                                                ReturnValues::Price)
                    .Price;

    double Cd = VanillaOptionBinomialTreeModel (Sd, K, r, sigma, T - t, delta,
                                                optionType, steps - 1,
                                                ReturnValues::Price)
                    .Price;

    // Delta
    result.Delta = (Cu - Cd) / (Su - Sd);

    // Gamma
    double Suu = Su * u;
    double Sud = Su * d;
    double Sdd = Sd * d;

    double Cuu = VanillaOptionBinomialTreeModel (Suu, K, r, sigma, T - 2 * t,
                                                 delta, optionType, steps - 2,
                                                 ReturnValues::Price)
                     .Price;

    double Cud = VanillaOptionBinomialTreeModel (Sud, K, r, sigma, T - 2 * t,
                                                 delta, optionType, steps - 2,
                                                 ReturnValues::Price)
                     .Price;

    double Cdd = VanillaOptionBinomialTreeModel (Sdd, K, r, sigma, T - 2 * t,
                                                 delta, optionType, steps - 2,
                                                 ReturnValues::Price)
                     .Price;

    double mid = (Suu - Sdd) / 2.0;
    result.Gamma = (Cuu - 2 * Cud + Cdd) / (mid * mid);
    std::println ("Up BT: {}, Down BT: {}, MID: {}, UD: {}", Cuu, Cdd, mid,
                  Cud);

    // Other Greeks

    // Theta
    double dT = 1.90 / 365.0;
    double theta_up =
        VanillaOptionBinomialTreeModel (S, K, r, sigma, (T + dT), delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;

    double theta_down =
        VanillaOptionBinomialTreeModel (S, K, r, sigma, (T - dT), delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;
    result.Theta = (theta_up - theta_down) / 2 * dT;
    // normalize
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;
    double vega_up =
        VanillaOptionBinomialTreeModel (S, K, r, sigma + dSigma, T, delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;

    double vega_down =
        VanillaOptionBinomialTreeModel (S, K, r, sigma - dSigma, T, delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;
    result.Vega = (vega_up - vega_down) / 2 * dSigma;
    // Normalize
    result.Vega *= 100.0;

    double dr = 0.01;
    double rho_up =
        VanillaOptionBinomialTreeModel (S, K, r + dr, sigma, T, delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;

    double rho_down =
        VanillaOptionBinomialTreeModel (S, K, r - dr, sigma, T, delta,
                                        optionType, steps, ReturnValues::Price)
            .Price;
    result.Rho = (rho_up - rho_down) / 2 * dr;
    // Normalize
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double Phi_up =
        VanillaOptionBinomialTreeModel (S, K, r, sigma, T, delta + ddelta,
                                        optionType, steps, ReturnValues::Price)
            .Price;

    double Phi_down =
        VanillaOptionBinomialTreeModel (S, K, r, sigma, T, delta + ddelta,
                                        optionType, steps, ReturnValues::Price)
            .Price;
    result.Phi = (Phi_up - Phi_down) / 2 * dr;
    // Normalize
    result.Phi *= 100.0;

    return result;
}

/* Calculates options price using Monte Carlo Sim
    S: Ppot Price
    K: Strike Price
    R: Risk Free Intrest Rate
    Sigma: Volatility
    T: Expiry in years
    Delta: Continuous Dividend Rate
    OptionType: Put or Call
    num_simulations: The current time, t = 0.0 for now
    ReturnValues: To return just Price or Greeks
*/
OptionValues
VanillaOptionMonteCarlo (double S, double K, double r, double sigma, double T,
                         double delta, OptionType option_type,
                         unsigned num_simulations, ReturnValues returnType)
{

    // Private method to calculate the payoff
    auto calculate_payoff = [&] (double Stock)
    {
        return (option_type == OptionType::Call) ? std::max (Stock - K, 0.0)
                                                 : std::max (K - Stock, 0.0);
    };

    OptionValues result;

    // Random Normal Values
    std::random_device rd;
    std::default_random_engine generator (rd ());
    std::normal_distribution<double> distribution (0.0, 1.0);
    std::vector<double> random_values (num_simulations);
    std::ranges::generate (random_values.begin (), random_values.end (),
                           [&] () { return distribution (generator); });

    double presentValue = exp (-r * T);
    double drift = (r - delta - 0.5 * std::pow (sigma, 2)) * T;
    double std = sigma * sqrt (T);

    double sum = 0.0;
    for (unsigned i : std::views::iota (0u, num_simulations))
    {
        double stockPrice = S * exp (drift + std * random_values[i]);

        double payoff = calculate_payoff (stockPrice);

        sum += payoff;
    }
    result.Price = presentValue * (sum / num_simulations);
    if (returnType == ReturnValues::Price)
    {
        return result;
    }

    // Delta/Gamma
    double dS = 1;
    double sum_up_delta = 0.0;
    double sum_down_delta = 0.0;

    // Theta
    double dT = 1.90 / 365.0;
    double sum_up_theta = 0.0;
    double sum_down_theta = 0.0;

    // Vega
    double dSigma = 0.01;
    double sum_up_vega = 0.0;
    double sum_down_vega = 0.0;

    // Rho
    double dr = 0.01;
    double sum_up_rho = 0.0;
    double sum_down_rho = 0.0;

    // Phi
    double ddelta = 0.01;
    double sum_up_phi = 0.0;
    double sum_down_phi = 0.0;

    for (unsigned i : std::views::iota (0u, num_simulations))
    {
        // Delta/Gamma
        double stockPrice_up_delta =
            (S + dS) * exp ((r - delta - 0.5 * std::pow (sigma, 2)) * T +
                            (sigma * sqrt (T)) * random_values[i]);
        double stockPrice_down_delta =
            (S - dS) * exp ((r - delta - 0.5 * std::pow (sigma, 2)) * T +
                            +(sigma * sqrt (T)) * random_values[i]);

        sum_up_delta += calculate_payoff (stockPrice_up_delta);
        sum_down_delta += calculate_payoff (stockPrice_down_delta);

        // Theta
        double stockPrice_up_theta =
            S * exp ((r - delta - 0.5 * std::pow (sigma, 2)) * (T + dT) +
                     (sigma * sqrt (T + dT)) * random_values[i]);
        double stockPrice_down_theta =
            S * exp ((r - delta - 0.5 * std::pow (sigma, 2)) * (T - dT) +
                     (sigma * sqrt (T - dT)) * random_values[i]);

        sum_up_theta += calculate_payoff (stockPrice_up_theta);
        sum_down_theta += calculate_payoff (stockPrice_down_theta);

        // Vega
        double stockPrice_up_vega =
            S * exp ((r - delta - 0.5 * std::pow ((sigma + dSigma), 2)) * T +
                     ((sigma + dSigma) * sqrt (T)) * random_values[i]);
        double stockPrice_down_vega =
            S * exp ((r - delta - 0.5 * std::pow ((sigma - dSigma), 2)) * T +
                     ((sigma - dSigma) * sqrt (T)) * random_values[i]);

        sum_up_vega += calculate_payoff (stockPrice_up_vega);
        sum_down_vega += calculate_payoff (stockPrice_down_vega);

        // Rho
        double stockPrice_up_rho =
            S * exp (((r + dr) - delta - 0.5 * std::pow (sigma, 2)) * T +
                     (sigma * sqrt (T)) * random_values[i]);
        double stockPrice_down_rho =
            S * exp (((r - dr) - delta - 0.5 * std::pow (sigma, 2)) * T +
                     (sigma * sqrt (T)) * random_values[i]);

        sum_up_rho += calculate_payoff (stockPrice_up_rho);
        sum_down_rho += calculate_payoff (stockPrice_down_rho);

        // Phi
        double stockPrice_up_phi =
            S * exp ((r - (delta + ddelta) - 0.5 * std::pow (sigma, 2)) * T +
                     (sigma * sqrt (T)) * random_values[i]);
        double stockPrice_down_phi =
            S * exp ((r - (delta - ddelta) - 0.5 * std::pow (sigma, 2)) * T +
                     (sigma * sqrt (T)) * random_values[i]);

        sum_up_phi += calculate_payoff (stockPrice_up_phi);
        sum_down_phi += calculate_payoff (stockPrice_down_phi);
    }
    // Delta Average,
    double up_price_delta_average =
        exp (-r * T) * (sum_up_delta / num_simulations);
    double down_price_delta_average =
        exp (-r * T) * (sum_down_delta / num_simulations);

    result.Delta = (up_price_delta_average - down_price_delta_average) / 2 * dS;

    // Gamma Result using Equations 3.19
    std::println ("Up MC: {}, Down Mc: {}", up_price_delta_average,
                  down_price_delta_average);
    result.Gamma =
        (up_price_delta_average - 2 * result.Price + down_price_delta_average) /
        (dS * dS);

    // Theta result using Equations 3.18
    double up_price_theta_average =
        exp (-r * (T + dT)) * (sum_up_theta / num_simulations);
    double down_price_theta_average =
        exp (-r * (T - dT)) * (sum_down_theta / num_simulations);

    result.Theta = (up_price_theta_average - down_price_theta_average) / 2 * dT;
    // normalize
    result.Theta *= 100.0;

    // Vega result using Equations 3.18
    double up_price_vega_average =
        exp (-r * T) * (sum_up_vega / num_simulations);
    double down_price_vega_average =
        exp (-r * T) * (sum_down_vega / num_simulations);

    result.Vega =
        (up_price_vega_average - down_price_vega_average) / 2 * dSigma;
    // Normalize
    result.Vega *= 100.0;

    // Rho result using Equations 3.18
    double up_price_rho_average =
        exp (-(r + dr) * T) * (sum_up_rho / num_simulations);
    double down_price_rho_average =
        exp (-(r - dr) * T) * (sum_down_rho / num_simulations);

    result.Rho = (up_price_rho_average - down_price_rho_average) / 2 * dr;
    // Normalize
    result.Rho *= 100.0;

    // Phi
    double up_price_phi_average = exp (-r * T) * (sum_up_phi / num_simulations);
    double down_price_phi_average =
        exp (-r * T) * (sum_down_phi / num_simulations);

    if (delta != 0.0)
    {
        result.Phi =
            (up_price_phi_average - down_price_phi_average) / 2 * ddelta;
        // Normalize it
        result.Phi *= 100.0;
    }
    else
        result.Phi = 0.0;

    return result;
}

/************************************************************/

// Methods useful for pricing Asian Options

// Calculate d1 for the Black-Scholes,  same formula as before
double
calculateD1 (double new_delta, double new_sigma, double new_r, double S,
             double K, double T, double t = 0.0)
{

    double d1 = (log (S / K) +
                 (new_r - new_delta + pow (new_sigma, 2) * 0.5) * (T - t)) /
                (new_sigma * sqrt (T - t));
    return d1;
}

// Calculate d1 for the Black-Scholes, same formula as before
double
calculateD2 (double new_delta, double new_sigma, double new_r, double S,
             double K, double T, double t = 0.0)
{
    double d2 = (log (S / K) +
                 (new_r - new_delta - pow (new_sigma, 2) * 0.5) * (T - t)) /
                (new_sigma * sqrt (T - t));
    return d2;
}

/************************************************************/
// Pricing Methods for Asian Options

/*
Calculates the options price for Asian Options
Black-Scholes Continouse average.
    S : Spot Price
    K : Strike Price
    r : Risk Free Rate
    sigma : Volatility
    T : Expiry in years
    delta : Continuous Dividend Rate
    option_type : Call or Put
    Payoff_type : Price or Strike
    t : current time, t = 0.0
*/
OptionValues
AsianOptionBlackScholesGeometricContinuousAvg (double S, double K, double r,
                                               double sigma, double T,
                                               double delta,
                                               OptionType option_type,
                                               PayoffType payoff_type, double t,
                                               ReturnValues returnVal)
{
    // Fixed = Price
    OptionValues result;

    double sigmaStarStar = sigma / sqrt (3);
    double deltaStar = (r + delta) * 0.5 + (sigma * sigma / 12);

    if (payoff_type == PayoffType::Price)
    {
        double d1 = calculateD1 (deltaStar, sigmaStarStar, r, S, K, T);
        double d2 = calculateD2 (deltaStar, sigmaStarStar, r, S, K, T);

        double price =
            (option_type == OptionType::Call)
                ? S * exp (-deltaStar * (T - t)) * NormalCDF (d1) -
                      K * std::exp (-r * (T - t)) * NormalCDF (d2)
                : K * std::exp (-r * (T - t)) * NormalCDF (-d2) -
                      S * std::exp (-deltaStar * (T - t)) * NormalCDF (-d1);
        result.Price = price;
    }
    else if (payoff_type == PayoffType::Strike)
    {
        double d1 = calculateD1 (delta, sigmaStarStar, deltaStar, S, K, T);
        double d2 = calculateD2 (delta, sigmaStarStar, deltaStar, S, K, T);

        double price = (option_type == OptionType::Call)
                           ? S * exp (-delta * (T - t)) * NormalCDF (d1) -
                                 K * exp (-deltaStar * (T - t)) * NormalCDF (d2)
                           : K * exp (-deltaStar * (T - t)) * NormalCDF (-d2) -
                                 S * exp (-delta * (T - t)) * NormalCDF (-d1);

        result.Price = price;
    }

    if (returnVal == ReturnValues::Price)
    {
        return result;
    }

    // Delta/ Gamma
    double dS = 1.00;
    double delta_up = AsianOptionBlackScholesGeometricContinuousAvg (
                          S + dS, K, r, sigma, T, delta, option_type,
                          payoff_type, t, ReturnValues::Price)
                          .Price;
    double delta_down = AsianOptionBlackScholesGeometricContinuousAvg (
                            S - dS, K, r, sigma, T, delta, option_type,
                            payoff_type, t, ReturnValues::Price)
                            .Price;
    result.Delta = (delta_up - delta_down) / (2 * dS);
    result.Gamma = (delta_up - 2 * result.Price + delta_down) / (dS * dS);

    // Theta
    double dT = 1.90 / 365.0;
    double theta_up = AsianOptionBlackScholesGeometricContinuousAvg (
                          S, K, r, sigma, T + dT, delta, option_type,
                          payoff_type, t, ReturnValues::Price)
                          .Price;
    double theta_down = AsianOptionBlackScholesGeometricContinuousAvg (
                            S, K, r, sigma, T - dT, delta, option_type,
                            payoff_type, t, ReturnValues::Price)
                            .Price;
    result.Theta = (theta_up - theta_down) / (2 * dT);
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;
    double vega_up = AsianOptionBlackScholesGeometricContinuousAvg (
                         S, K, r, sigma + dSigma, T, delta, option_type,
                         payoff_type, t, ReturnValues::Price)
                         .Price;
    double vega_down = AsianOptionBlackScholesGeometricContinuousAvg (
                           S, K, r, sigma - dSigma, T, delta, option_type,
                           payoff_type, t, ReturnValues::Price)
                           .Price;

    result.Vega = (vega_up - vega_down) / (2 * dSigma);
    result.Vega *= 100.0;

    // Rho
    double dr = 0.01;
    double rho_up = AsianOptionBlackScholesGeometricContinuousAvg (
                        S, K, r + dr, sigma, T, delta, option_type, payoff_type,
                        t, ReturnValues::Price)
                        .Price;
    double rho_down = AsianOptionBlackScholesGeometricContinuousAvg (
                          S, K, r - dr, sigma, T, delta, option_type,
                          payoff_type, t, ReturnValues::Price)
                          .Price;
    result.Rho = (rho_up - rho_down) / (2 * dr);
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double phi_up = AsianOptionBlackScholesGeometricContinuousAvg (
                        S, K, r, sigma, T, delta + ddelta, option_type,
                        payoff_type, t, ReturnValues::Price)
                        .Price;
    double phi_down = AsianOptionBlackScholesGeometricContinuousAvg (
                          S, K, r, sigma, T, delta - ddelta, option_type,
                          payoff_type, t, ReturnValues::Price)
                          .Price;
    result.Phi = (phi_up - phi_down) / (2 * ddelta);
    result.Phi *= 100.0;

    return result;
}

/*
Calculates the options price for Asian Options
Black-Scholes Discreet average.
    S : Spot Price
    K : Strike Price
    r : Risk Free Rate
    sigma : Volatility
    T : Expiry in years
    delta : Continuous Dividend Rate
    N : number of averages
    option_type : Call or Put
    Payoff_type : Price or Strike
    t : current time, t = 0.0
*/
OptionValues
AsianOptionBlackScholesGeometricDiscreteAve (
    double S, double K, double r, double sigma, double T, double delta,
    unsigned N, OptionType option_type, PayoffType payoff_type,
    ReturnValues returnVal, double t = 0.0)
{
    OptionValues result;
    double n = static_cast<double> (N);
    double deltaStar = (0.5) * ((n + 1) / n) *
                       (r + (delta + (sigma * sigma) * 0.5) -
                        (sigma * sigma) * (2 * n + 1) / (6 * n));

    if (N == 1)
    {
        result.Price = BlackScholes (S, K, r, sigma, T, delta, option_type, t,
                                     ReturnValues::Price)
                           .Price;
    }
    else if (N > 1 && payoff_type == PayoffType::Price)
    {
        double sigmaStar = (sigma / n) * sqrt (((n + 1) * (2 * n + 1) * T) / 6);

        double d1 = calculateD1 (deltaStar, sigmaStar, r, S, K, T);
        double d2 = calculateD2 (deltaStar, sigmaStar, r, S, K, T);

        double price =
            (option_type == OptionType::Call)
                ? S * exp (-deltaStar * (T - t)) * NormalCDF (d1) -
                      K * std::exp (-r * (T - t)) * NormalCDF (d2)

                : K * std::exp (-r * (T - t)) * NormalCDF (-d2) -
                      S * std::exp (-deltaStar * (T - t)) * NormalCDF (-d1);
        result.Price = price;
    }
    else if (N > 1 && payoff_type == PayoffType::Strike)
    {
        double sigmaStarStar = (sigma / n) * sqrt ((n + 1) * (2 * n + 1) / 6);

        double d1 = calculateD1 (delta, sigmaStarStar, deltaStar, S, K, T);
        double d2 = calculateD2 (delta, sigmaStarStar, deltaStar, S, K, T);
        double price = (option_type == OptionType::Call)
                           ? S * exp (-delta * (T - t)) * NormalCDF (d1) -
                                 K * exp (-deltaStar * (T - t)) * NormalCDF (d2)
                           : K * exp (-deltaStar * (T - t)) * NormalCDF (-d2) -
                                 S * exp (-delta * (T - t)) * NormalCDF (-d1);

        result.Price = price;
    }

    if (returnVal == ReturnValues::Price)
    {
        return result;
    }

    // Delta/ Gamma
    double dS = 1.00;
    double delta_up = AsianOptionBlackScholesGeometricDiscreteAve (
                          S + dS, K, r, sigma, T, delta, N, option_type,
                          payoff_type, ReturnValues::Price)
                          .Price;
    double delta_down = AsianOptionBlackScholesGeometricDiscreteAve (
                            S - dS, K, r, sigma, T, delta, N, option_type,
                            payoff_type, ReturnValues::Price)
                            .Price;

    result.Delta = (delta_up - delta_down) / (2 * dS);
    result.Gamma = (delta_up - 2 * result.Price + delta_down) / (dS * dS);

    // Theta
    double dT = 1.90 / 365.0;
    double theta_up = AsianOptionBlackScholesGeometricDiscreteAve (
                          S, K, r, sigma, T + dT, delta, N, option_type,
                          payoff_type, ReturnValues::Price)
                          .Price;
    double theta_down = AsianOptionBlackScholesGeometricDiscreteAve (
                            S, K, r, sigma, T - dT, delta, N, option_type,
                            payoff_type, ReturnValues::Price)
                            .Price;
    result.Theta = (theta_up - theta_down) / (2 * dT);
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;
    double vega_up = AsianOptionBlackScholesGeometricDiscreteAve (
                         S, K, r, sigma + dSigma, T, delta, N, option_type,
                         payoff_type, ReturnValues::Price)
                         .Price;
    double vega_down = AsianOptionBlackScholesGeometricDiscreteAve (
                           S, K, r, sigma - dSigma, T, delta, N, option_type,
                           payoff_type, ReturnValues::Price)
                           .Price;

    result.Vega = (vega_up - vega_down) / (2 * dSigma);
    result.Vega *= 100.0;

    // Rho
    double dr = 0.01;
    double rho_up = AsianOptionBlackScholesGeometricDiscreteAve (
                        S, K, r + dr, sigma, T, delta, N, option_type,
                        payoff_type, ReturnValues::Price)
                        .Price;
    double rho_down = AsianOptionBlackScholesGeometricDiscreteAve (
                          S, K, r - dr, sigma, T, delta, N, option_type,
                          payoff_type, ReturnValues::Price)
                          .Price;
    result.Rho = (rho_up - rho_down) / (2 * dr);
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double phi_up = AsianOptionBlackScholesGeometricDiscreteAve (
                        S, K, r, sigma, T, delta + ddelta, N, option_type,
                        payoff_type, ReturnValues::Price)
                        .Price;
    double phi_down = AsianOptionBlackScholesGeometricDiscreteAve (
                          S, K, r, sigma, T, delta - ddelta, N, option_type,
                          payoff_type, ReturnValues::Price)
                          .Price;
    result.Phi = (phi_up - phi_down) / (2 * ddelta);
    result.Phi *= 100.0;

    return result;
}

/* Uses the Binomial Tree Model to calculate the price of the
Asian options.
    S :Spot Price
    K : Strike Price
    r : Risk Free Intrest Rate
    sigma : Volatility
    T:  Expiry in years
    Delta Continuous Dividend Rate
    type: Call or Put
    n: Amount of branches we are breaking into
    average_type:  Geometric or Arithmetic
    payoff_type:  Price or Strike
    ReturnValues: To return just Price or Greeks
*/
OptionValues
AsianOptionBinomialTreeModel (double S, double K, double r, double sigma,
                              double T, double delta, unsigned n,
                              OptionType option_type, AverageType average_type,
                              PayoffType payoff_type, ReturnValues returnVal)
{

    OptionValues result;

    double price = 0.0;
    double t = T / n;
    double discount = exp (-r * T);
    double u = exp ((r - delta) * t + sigma * sqrt (t));
    double d = exp ((r - delta) * t - sigma * sqrt (t));
    double pstar = (exp ((r - delta) * t) - d) / (u - d);
    double totalSteps = std::pow (2, n);

    for (int k = 0; k < totalSteps; ++k)
    {
        std::string bits = toBinaryString (k, n);
        std::vector<double> stockPricePath (bits.size ());
        double currentPrice = S;
        for (unsigned i : std::views::iota (0u, bits.size ()))
        {
            currentPrice *= (bits[i] == '1') ? u : d;
            stockPricePath[i] = currentPrice;
        }

        int upMoves = std::count (bits.begin (), bits.end (), '1');

        double probability =
            std::pow (pstar, upMoves) * std::pow (1.0 - pstar, n - upMoves);

        double average = (average_type == AverageType::Arithmetic)
                             ? ArithmeticAverage (stockPricePath)
                             : GeometricAverage (stockPricePath);

        double payoff = 0.0;
        if (payoff_type == PayoffType::Price)
        {
            payoff = (option_type == OptionType::Call)
                         ? std::max (average - K, 0.0)
                         : std::max (K - average, 0.0);
        }
        else if (payoff_type == PayoffType::Strike)
        {
            payoff = (option_type == OptionType::Call)
                         ? std::max (currentPrice - average, 0.0)
                         : std::max (average - currentPrice, 0.0);
        }
        price += probability * payoff;
    }
    price *= discount;
    result.Price = price;

    if (returnVal == ReturnValues::Price)
    {
        return result;
    }

    // Calculate Delta
    double Su = S * u;
    double Sd = S * d;
    double Cu = AsianOptionBinomialTreeModel (Su, K, r, sigma, T - t, delta,
                                              n - 1, option_type, average_type,
                                              payoff_type, ReturnValues::Price)
                    .Price;

    double Cd = AsianOptionBinomialTreeModel (Sd, K, r, sigma, T - t, delta,
                                              n - 1, option_type, average_type,
                                              payoff_type, ReturnValues::Price)
                    .Price;

    // Delta
    result.Delta = (Cu - Cd) / (Su - Sd);

    // Gamma
    double Suu = Su * u;
    double Sud = Su * d;
    double Sdd = Sd * d;

    double Cuu = AsianOptionBinomialTreeModel (
                     Suu, K, r, sigma, T - 2 * t, delta, n - 2, option_type,
                     average_type, payoff_type, ReturnValues::Price)
                     .Price;

    double Cud = AsianOptionBinomialTreeModel (
                     Sud, K, r, sigma, T - 2 * t, delta, n - 2, option_type,
                     average_type, payoff_type, ReturnValues::Price)
                     .Price;

    double Cdd = AsianOptionBinomialTreeModel (
                     Sdd, K, r, sigma, T - 2 * t, delta, n - 2, option_type,
                     average_type, payoff_type, ReturnValues::Price)
                     .Price;

    double mid = (Suu - Sdd) / 2.0;
    result.Gamma = (Cuu - 2 * Cud + Cdd) / (mid * mid);

    // Other Greeks

    // Theta
    double dT = 1.90 / 365.0;
    double theta_up = AsianOptionBinomialTreeModel (
                          S, K, r, sigma, T + dT, delta, n, option_type,
                          average_type, payoff_type, ReturnValues::Price)
                          .Price;

    double theta_down = AsianOptionBinomialTreeModel (
                            S, K, r, sigma, T - dT, delta, n, option_type,
                            average_type, payoff_type, ReturnValues::Price)
                            .Price;
    result.Theta = (theta_up - theta_down) / 2 * dT;
    // normalize
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;
    double vega_up = AsianOptionBinomialTreeModel (
                         S, K, r, sigma + dSigma, T, delta, n, option_type,
                         average_type, payoff_type, ReturnValues::Price)
                         .Price;

    double vega_down = AsianOptionBinomialTreeModel (
                           S, K, r, sigma - dSigma, T, delta, n, option_type,
                           average_type, payoff_type, ReturnValues::Price)
                           .Price;
    result.Vega = (vega_up - vega_down) / 2 * dSigma;
    // Normalize
    result.Vega *= 100.0;

    double dr = 0.01;
    double rho_up = AsianOptionBinomialTreeModel (
                        S, K, r + dr, sigma, T, delta, n, option_type,
                        average_type, payoff_type, ReturnValues::Price)
                        .Price;

    double rho_down = AsianOptionBinomialTreeModel (
                          S, K, r - dr, sigma, T, delta, n, option_type,
                          average_type, payoff_type, ReturnValues::Price)
                          .Price;
    result.Rho = (rho_up - rho_down) / 2 * dr;
    // Normalize
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double Phi_up = AsianOptionBinomialTreeModel (
                        S, K, r, sigma, T, delta + ddelta, n, option_type,
                        average_type, payoff_type, ReturnValues::Price)
                        .Price;
    double Phi_down = AsianOptionBinomialTreeModel (
                          S, K, r, sigma, T, delta - ddelta, n, option_type,
                          average_type, payoff_type, ReturnValues::Price)
                          .Price;
    result.Phi = (Phi_up - Phi_down) / 2 * dr;
    // Normalize
    result.Phi *= 100.0;

    return result;
}

/* Calculates Asian options price using Monte Carlo Sim
    S: Spot Price
    K: Strike Price
    r: Risk Free Intrest Rate
    Sigma: Volatility
    T: Expiry in years
    Delta: Continuous Dividend Rate
    num_simulations: numer of simulations
    n: number of sampling for average
    OptionType: Put or Call
    average_type: Geometric, Arithmetic
    payoff_type: Price, or Strike
    ReturnValues: To return just Price or Greeks
*/
OptionValues
AsianOptionMonteCarlo (double S, double K, double r, double sigma, double T,
                       double delta, int number_of_simulations, int n,
                       OptionType option_type, AverageType average_type,
                       PayoffType payoff_type, ReturnValues returnVal)
{
    OptionValues result;
    std::random_device rd;
    std::default_random_engine generator (rd ());
    std::normal_distribution<double> distribution (0.0, 1.0);

    double simulationPayoffSum = 0.0;
    double discount = exp (-r * T);
    double dt = T / n;
    double std = sigma * sqrt (dt);

    for (int i = 0; i < number_of_simulations; ++i)
    {
        std::vector<double> stockPriceToAverage (n);
        double stock = S;
        stockPriceToAverage[0] = S;
        for (int j = 0; j < n; ++j)
        {
            double current = exp ((r - delta - (pow (sigma, 2) / 2)) * dt);
            current *= exp (std * distribution (generator));

            stock *= current;
            stockPriceToAverage.push_back (stock);
        }
        double average = (average_type == AverageType::Arithmetic)
                             ? ArithmeticAverage (stockPriceToAverage)
                             : GeometricAverage (stockPriceToAverage);

        double payoff = 0.0;
        if (payoff_type == PayoffType::Price)
        {
            payoff = (option_type == OptionType::Call)
                         ? std::max (average - K, 0.0)
                         : std::max (K - average, 0.0);
        }
        else if (payoff_type == PayoffType::Strike)
        {
            payoff = (option_type == OptionType::Call)
                         ? std::max (stock - average, 0.0)
                         : std::max (average - stock, 0.0);
        }
        simulationPayoffSum += payoff;
    }

    double expectedPayoff =
        simulationPayoffSum / static_cast<double> (number_of_simulations);
    double presentValue = expectedPayoff * discount;
    result.Price = presentValue;

    if (returnVal == ReturnValues::Price)
    {
        return result;
    }

    // Greeks

    // Delta/Gamma
    double dS = 1.00;
    double up_delta = AsianOptionMonteCarlo (
                          S + dS, K, r, sigma, T, delta, number_of_simulations,
                          n, option_type, average_type, payoff_type, returnVal)
                          .Price;
    double down_delta =
        AsianOptionMonteCarlo (S - dS, K, r, sigma, T, delta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;

    result.Delta = (up_delta - down_delta) / (2 * dS);
    result.Gamma = (up_delta - 2 * result.Price - down_delta) / (dS * dS);

    // Theta
    double dT = 1.90 / 365.0;
    double theta_up = AsianOptionMonteCarlo (
                          S, K, r, sigma, T + dT, delta, number_of_simulations,
                          n, option_type, average_type, payoff_type, returnVal)
                          .Price;

    double theta_down =
        AsianOptionMonteCarlo (S, K, r, sigma, T - dT, delta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;
    result.Theta = (theta_up - theta_down) / 2 * dT;
    // normalize
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;
    double vega_up =
        AsianOptionMonteCarlo (S, K, r, sigma + dSigma, T, delta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;

    double vega_down =
        AsianOptionMonteCarlo (S, K, r, sigma - dSigma, T, delta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;
    result.Vega = (vega_up - vega_down) / 2 * dSigma;
    // Normalize
    result.Vega *= 100.0;

    double dr = 0.01;
    double rho_up = AsianOptionMonteCarlo (
                        S, K, r + dr, sigma, T, delta, number_of_simulations, n,
                        option_type, average_type, payoff_type, returnVal)
                        .Price;

    double rho_down = AsianOptionMonteCarlo (
                          S, K, r - dr, sigma, T, delta, number_of_simulations,
                          n, option_type, average_type, payoff_type, returnVal)
                          .Price;
    result.Rho = (rho_up - rho_down) / 2 * dr;
    // Normalize
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double Phi_up =
        AsianOptionMonteCarlo (S, K, r, sigma, T, delta + ddelta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;
    double Phi_down =
        AsianOptionMonteCarlo (S, K, r, sigma, T, delta - ddelta,
                               number_of_simulations, n, option_type,
                               average_type, payoff_type, returnVal)
            .Price;
    result.Phi = (Phi_up - Phi_down) / 2 * dr;
    // Normalize
    result.Phi *= 100.0;

    return result;
}

// HHM Method:
double
DiscreteAsianHHM_Modified_Helper (double S,     // Spot
                                  double K,     // Strike
                                  double r,     // Risk-free rate
                                  double sigma, // Volatility
                                  double T,     // Expiry
                                  double delta, // Dividend yield
                                  int n,        // Number of averaging points
                                  OptionType type)
{
    double b, d1, d2, h;
    double EA, EA2, volA;
    double tmp_d;
    double OptionValue;

    b = r - delta;

    h = T / ((double) n);
    EA = S;

    if (b != 0.0)
    {
        EA *= (1.0 - exp (b * h * (double) (n + 1)));
        EA /= (1.0 - exp (b * h));
        EA /= (double) (n + 1);
    }

    if (b == 0.0)
    {
        tmp_d = (double) (n + 1);
    }
    else
    {
        tmp_d = 1.0 - exp (b * h * (double) (n + 1));
        tmp_d /= 1.0 - exp (b * h);
    }

    tmp_d -= (1.0 - exp ((b + b + (sigma * sigma)) * h * (double) (n + 1))) /
             (1.0 - exp ((b + b + (sigma * sigma)) * h));

    tmp_d *= 2.0;

    tmp_d /= 1.0 - exp ((b + sigma * sigma) * h);

    tmp_d += (1.0 - exp ((b + b + (sigma * sigma)) * h * (double) (n + 1))) /
             (1.0 - exp ((b + b + (sigma * sigma)) * h));

    EA2 = S * S;
    EA2 /= (double) ((n + 1) * (n + 1));
    EA2 *= tmp_d;

    volA = sqrt ((log (EA2) - (2.0 * log (EA))) / T);

    d1 = log (EA / K);
    d1 += 0.5 * volA * volA * T;
    d1 /= volA * sqrt (T);

    d2 = d1 - volA * sqrt (T);

    if (type == OptionType::Call)
    {
        OptionValue = EA * (erfc (-d1 / sqrt (2.0)) * 0.5);
        OptionValue -= K * (erfc (-d2 / sqrt (2.0)) * 0.5);
    }
    else
    {
        OptionValue = K * (erfc (d2 / sqrt (2.0)) * 0.5);
        OptionValue -= EA * (erfc (d1 / sqrt (2.0)) * 0.5);
    }

    OptionValue *= exp (-r * T);

    return OptionValue;
}

// Helper uses the symmetry
double
DiscreteAsianHHM_Modified (double S, double K, double r, double sigma, double T,
                           double delta, int n, OptionType optionType,
                           PayoffType payoffType)
{
    if (payoffType == PayoffType::Price)
    {
        return DiscreteAsianHHM_Modified_Helper (S, K, r, sigma, T, delta, n,
                                                 optionType);
    }
    else if (payoffType == PayoffType::Strike)
    {
        // floating strike symmetry

        if (optionType == OptionType::Call)
        {
            return DiscreteAsianHHM_Modified_Helper (S, K, delta, sigma, T, r,
                                                     n, OptionType::Put);
        }

        else if (optionType == OptionType::Put)
        {
            return DiscreteAsianHHM_Modified_Helper (S, K, delta, sigma, T, r,
                                                     n, OptionType::Call);
        }
    }

    return 0.0;
}

// Generic calculator that will calculate everything
OptionValues
AsianOptionHHM (double S, double K, double r, double sigma, double T,
                double delta, int n, OptionType optionType,
                PayoffType payoffType, ReturnValues returnVal)
{
    OptionValues result;

    // base price
    result.Price = DiscreteAsianHHM_Modified (S, K, r, sigma, T, delta, n,
                                              optionType, payoffType);

    if (returnVal == ReturnValues::Price)
        return result;

    // Delta & Gamma
    double dS = 1.0;
    double price_up = DiscreteAsianHHM_Modified (S + dS, K, r, sigma, T, delta,
                                                 n, optionType, payoffType);
    double price_down = DiscreteAsianHHM_Modified (
        S - dS, K, r, sigma, T, delta, n, optionType, payoffType);

    result.Delta = (price_up - price_down) / (2 * dS);
    result.Gamma = (price_up - 2 * result.Price + price_down) / (dS * dS);

    // Theta
    double dT = 1.9 / 365.0;
    double theta_up = DiscreteAsianHHM_Modified (S, K, r, sigma, T + dT, delta,
                                                 n, optionType, payoffType);
    double theta_down = DiscreteAsianHHM_Modified (
        S, K, r, sigma, T - dT, delta, n, optionType, payoffType);

    result.Theta = (theta_up - theta_down) / (2 * dT);
    result.Theta *= 100.0;

    // Vega
    double dSigma = 0.01;

    double vega_up = DiscreteAsianHHM_Modified (
        S, K, r, sigma + dSigma, T, delta, n, optionType, payoffType);

    double vega_down = DiscreteAsianHHM_Modified (
        S, K, r, sigma - dSigma, T, delta, n, optionType, payoffType);

    result.Vega = (vega_up - vega_down) / (2 * dSigma);
    result.Vega *= 100.0;

    // Rho
    double dr = 0.01;

    double rho_up = DiscreteAsianHHM_Modified (S, K, r + dr, sigma, T, delta, n,
                                               optionType, payoffType);

    double rho_down = DiscreteAsianHHM_Modified (S, K, r - dr, sigma, T, delta,
                                                 n, optionType, payoffType);

    result.Rho = (rho_up - rho_down) / (2 * dr);
    result.Rho *= 100.0;

    // Phi
    double ddelta = 0.01;
    double phi_up = DiscreteAsianHHM_Modified (
        S, K, r, sigma, T, delta + ddelta, n, optionType, payoffType);

    double phi_down = DiscreteAsianHHM_Modified (
        S, K, r, sigma, T, delta - ddelta, n, optionType, payoffType);

    result.Phi = (phi_up - phi_down) / (2 * ddelta);
    result.Phi *= 100.0;

    return result;
}