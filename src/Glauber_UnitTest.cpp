// Copyright @ Chun Shen 2026

#include "Glauber.h"

#include <cmath>
#include <memory>
#include <utility>
#include <vector>

#include "Parameters.h"
#include "Random.h"
#include "doctest.h"

using MCGlb::Glauber;
using MCGlb::Parameters;
using MCGlb::real;

TEST_CASE("Test remnants start at production points of strings") {
    Parameters parameter_list;
    parameter_list.set_parameter("Projectile", "O");
    parameter_list.set_parameter("Target", "O");
    parameter_list.set_parameter("roots", 7.7);
    parameter_list.set_parameter("b_max", 3.);
    parameter_list.set_parameter("useQuarks", 1);
    parameter_list.set_parameter("use_roots_distribution", 0);
    auto ran_gen = std::make_shared<RandomUtil::Random>(23, 0., 1., 1.);
    Glauber glauber(parameter_list, ran_gen);

    int n_remnants = 0;
    for (int iev = 0; iev < 5; iev++) {
        glauber.make_nuclei();
        glauber.make_collision_schedule();
        const int n_scheduled = glauber.decide_QCD_strings_production();
        glauber.perform_string_production();
        const auto strings = glauber.get_QCD_strings_output_list();
        // no string is skipped at this energy, so the first n_scheduled rows
        // are the strings and the rest are the remnants
        REQUIRE(static_cast<int>(strings.size()) > n_scheduled);
        for (unsigned int i = n_scheduled; i < strings.size(); i++) {
            // (tau_0, eta_s_0) must be the production point of a string
            bool matched = false;
            for (int j = 0; j < n_scheduled; j++) {
                matched =
                    matched
                    || (std::abs(strings[i][3] - strings[j][3]) < 1e-8
                        && std::abs(strings[i][4] - strings[j][4]) < 1e-8);
            }
            CHECK(matched);
            n_remnants++;
        }
    }
    CHECK(n_remnants > 50);
}

TEST_CASE("Test charges of partons in strings are not put on remnants") {
    Parameters parameter_list;
    parameter_list.set_parameter("Projectile", "p");
    parameter_list.set_parameter("Target", "p");
    parameter_list.set_parameter("roots", 200.);
    parameter_list.set_parameter("b_max", 1.);
    parameter_list.set_parameter("useQuarks", 1);
    parameter_list.set_parameter("ISBaryonInStringJunction", 1);
    parameter_list.set_parameter("FSBaryonFluctStringBreaking", 0);
    parameter_list.set_parameter("FSElectricQFluctStringBreaking", 0);
    parameter_list.set_parameter("fluct_Nstrings_per_NN_collision", 0);
    parameter_list.set_parameter("use_roots_distribution", 0);
    auto ran_gen = std::make_shared<RandomUtil::Random>(23, 0., 1., 1.);
    Glauber glauber(parameter_list, ran_gen);

    int n_events = 0;
    while (n_events < 100) {
        glauber.make_nuclei();
        if (glauber.make_collision_schedule() == 0) continue;
        n_events++;
        REQUIRE(glauber.decide_QCD_strings_production() == 1);
        glauber.perform_string_production();
        const auto strings = glauber.get_QCD_strings_output_list();
        // Each end of the string carries a valence quark (electric charge) or
        // the soft parton (baryon number).
        for (int side = 0; side < 2; side++) {
            const real baryon = strings[0][23 + side];
            const real charge = strings[0][25 + side];
            CHECK((std::abs(charge) > 0.1 || std::abs(baryon - 1.) < 1e-12));
            real total_baryon = 0.;
            real total_charge = 0.;
            for (const auto &string_i : strings) {
                total_baryon += string_i[23 + side];
                total_charge += string_i[25 + side];
            }
            CHECK(total_baryon == doctest::Approx(1.));
            CHECK(total_charge == doctest::Approx(1.));
        }
    }
}
