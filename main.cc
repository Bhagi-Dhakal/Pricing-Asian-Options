/*
  Filename   : main.cc
  Author     : Bhagi Dhakal
  Description: Option Pricing Examples
  Compile    : Use MakeFile
*/

// System Imports
#include <print>
#include <unistd.h>
#include <vector>

// Local Imports
#include "PricingMethod.hpp"

int
main ()
{
    double S = 100.0;
    double K = 100.0;
    double r = 0.035;
    double sigma = 0.2;
    double T = 1.0;
    double delta = 0.02;
    unsigned n = 12; // steps
    unsigned Simulations = 1000000;
    OptionType type_call = OptionType::Call;
    OptionType type_put = OptionType::Put;
    PayoffType payoff_strike = PayoffType::Strike;
    PayoffType payoff_price = PayoffType::Price;
    AverageType ave_geo = AverageType::Geometric;
    AverageType ave_ari = AverageType::Arithmetic;

    OptionValues result_call_bs = BlackScholes (
        S, K, r, sigma, T, delta, type_call, 0.0, ReturnValues::Price);

    std::println ("Call BS: \n {}", result_call_bs);
    std::println ();
    OptionValues result_put_bs = BlackScholes (
        S, K, r, sigma, T, delta, type_put, 0.0, ReturnValues::Price);
    std::println ("Put BS: \n {}", result_put_bs);
    std::println ();

    // Tree
    OptionValues result_call_BT = VanillaOptionBinomialTreeModel (
        S, K, r, sigma, T, delta, type_call, n, ReturnValues::Price);
    std::println ("Call BT: \n {}", result_call_BT);
    std::println ();

    OptionValues result_put_BT = VanillaOptionBinomialTreeModel (
        S, K, r, sigma, T, delta, type_put, n, ReturnValues::Price);
    std::println ("Put BT: \n {}", result_put_BT);
    std::println ();

    // MC
    OptionValues result_call_MC = VanillaOptionMonteCarlo (
        S, K, r, sigma, T, delta, type_call, Simulations, ReturnValues::Price);
    std::println ("Call MC: \n {}", result_call_MC);
    std::println ();

    OptionValues result_put_MC = VanillaOptionMonteCarlo (
        S, K, r, sigma, T, delta, type_put, Simulations, ReturnValues::Price);
    std::println ("Put MC: \n {}", result_put_MC);
    std::println ();

    // Asian Options
    std::vector<unsigned> Ns {1, 2, 6, 12, 100};

    for (auto& val : Ns)
    {
        double price = AsianOptionBlackScholesGeometricDiscreteAve (
                           S, K, r, sigma, T, delta, val, type_call,
                           payoff_price, ReturnValues::Price)
                           .Price;

        std::println ("N: {}, Price: {}", val, price);
    }

    double n_inf = AsianOptionBlackScholesGeometricContinuousAvg (
                       S, K, r, sigma, T, delta, type_call, payoff_price, 0.0,
                       ReturnValues::Price)
                       .Price;
    std::println ("N: Inf, Price: {}", n_inf);

    double MC_asian = AsianOptionBinomialTreeModel (
                          S, K, r, sigma, T, delta, n, type_call, ave_ari,
                          payoff_strike, ReturnValues::Price)
                          .Price;
    std::println ("Asian Options Price, (n : {}): {}", n, MC_asian);

    return 0;
}
