// Copyright (C) 2018 Chun Shen
#include "Nucleus.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "LHAPDF/LHAPDF.h"
#include "Parameters.h"
#include "doctest.h"

using MCGlb::MomentumVec;
using MCGlb::Nucleus;
using MCGlb::Parameters;
using MCGlb::real;
using MCGlb::SpatialVec;
using MCGlb::WoodsSaxonParam;

TEST_CASE("Test random seed") {
    int seed = 23;
    Parameters parameter_list;
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(seed, 0., 1.0));
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    CHECK(test_nucleus.get_random_seed() == seed);
}

TEST_CASE("Test clone the nucleus") {
    Parameters parameter_list;
    auto ran_gen = std::make_shared<RandomUtil::Random>(23, 0., 1., 1.);
    Nucleus nucleus("Pb", ran_gen, parameter_list);
    nucleus.set_dmin(0.9);
    nucleus.generate_nucleus_3d_configuration();
    nucleus.add_a_participant(nucleus.get_nucleon(0));
    const auto position = nucleus.get_nucleon(0)->get_x();

    auto clone =
        nucleus.clone(std::make_shared<RandomUtil::Random>(*ran_gen, 1));
    CHECK(clone->get_nucleus_A() == 208);
    CHECK(clone->get_nucleon_minimum_distance() == 0.9);
    CHECK(
        clone->get_woods_saxon_parameters()
        == nucleus.get_woods_saxon_parameters());
    CHECK(clone->get_number_of_nucleons() == 0);
    CHECK(clone->get_number_of_wounded_nucleons() == 0);

    // sampling the clone leaves the original nucleus and its stream unchanged
    const auto state = *ran_gen->getRanGenerator();
    clone->generate_nucleus_3d_configuration();
    clone->sample_valence_quarks_inside_nucleons(200., 1);
    CHECK(clone->get_number_of_nucleons() == 208);
    CHECK(nucleus.get_nucleon(0)->get_x() == position);
    CHECK(nucleus.get_number_of_wounded_nucleons() == 1);
    CHECK(*ran_gen->getRanGenerator() == state);
}

TEST_CASE("Test set nucleus parameters") {
    Parameters parameter_list;
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.0));
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    test_nucleus.set_nucleus_parameters("p");
    CHECK(test_nucleus.get_nucleus_A() == 1);
    CHECK(test_nucleus.get_nucleus_Z() == 1);
    auto WS_params = test_nucleus.get_woods_saxon_parameters();
    WoodsSaxonParam WS_params_p = {0.17, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0, 0};
    CHECK(WS_params == WS_params_p);

    test_nucleus.set_nucleus_parameters("Au");
    CHECK(test_nucleus.get_nucleus_A() == 197);
    CHECK(test_nucleus.get_nucleus_Z() == 79);
    WS_params = test_nucleus.get_woods_saxon_parameters();
    WoodsSaxonParam WS_params_Au = {0.17, 0.0,   6.38, 0.505, -0.13,
                                    0.0,  -0.03, 0,    0};
    CHECK(WS_params == WS_params_Au);
}

TEST_CASE("Test generate nucleus configuratin") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    CHECK(parameter_list.get_d_min() == 0.0);
    parameter_list.set_parameter("d_min", 0.9);
    Nucleus test_nucleus("p", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    CHECK(test_nucleus.get_number_of_nucleons() == 1);
    auto test_nucleon = (*test_nucleus.get_nucleon(0));
    auto nucleon_x = test_nucleon.get_x();
    SpatialVec x_check = {0.0, 0.0, 0.0, 0.0};
    CHECK(nucleon_x == x_check);

    test_nucleus.set_nucleus_parameters("d");
    test_nucleus.generate_nucleus_3d_configuration();
    CHECK(test_nucleus.get_number_of_nucleons() == 2);
    auto nucleon1 = *test_nucleus.get_nucleon(0);
    auto nucleon2 = *test_nucleus.get_nucleon(1);
    auto nucleon1_x = nucleon1.get_x();
    auto nucleon2_x = nucleon2.get_x();
    CHECK(nucleon1_x[0] == nucleon2_x[0]);
    CHECK(nucleon1_x[1] == -nucleon2_x[1]);
    CHECK(nucleon1_x[2] == -nucleon2_x[2]);
    CHECK(nucleon1_x[3] == -nucleon2_x[3]);

    test_nucleus.set_nucleus_parameters("Au");
    test_nucleus.generate_nucleus_3d_configuration();
    CHECK(
        test_nucleus.get_number_of_nucleons() == test_nucleus.get_nucleus_A());
    CHECK(test_nucleus.get_nucleon_minimum_distance() == 0.9);
    test_nucleus.set_dmin(1.5);
    CHECK(test_nucleus.get_nucleon_minimum_distance() == 1.5);
}

TEST_CASE("Test shift the nucleus") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus("p", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    SpatialVec x_shift = {0.0, 1.0, 0.0, -1.0};
    test_nucleus.shift_nucleus(x_shift);
    CHECK(test_nucleus.get_nucleon(0)->get_x() == x_shift);
}

namespace {

std::vector<SpatialVec> get_positions(Nucleus &nucleus) {
    std::vector<SpatialVec> positions;
    for (const auto &it : (*nucleus.get_nucleon_list())) {
        positions.push_back(it->get_x());
    }
    return (positions);
}

real max_difference(
    const std::vector<SpatialVec> &a, const std::vector<SpatialVec> &b) {
    REQUIRE(a.size() == b.size());
    real diff = 0.;
    for (unsigned int n = 0; n < a.size(); n++) {
        for (int i = 0; i < 4; i++) {
            diff = std::max(diff, std::abs(a[n][i] - b[n][i]));
        }
    }
    return (diff);
}

real max_mean_position(const std::vector<SpatialVec> &positions) {
    real diff = 0.;
    for (int i = 1; i < 4; i++) {
        real mean = 0.;
        for (const auto &x : positions) mean += x[i] / positions.size();
        diff = std::max(diff, std::abs(mean));
    }
    return (diff);
}

// Active right-handed rotation about one axis (1: x, 2: y, 3: z).
std::vector<SpatialVec> rotate_about_axis(
    std::vector<SpatialVec> positions, const int axis, const real angle) {
    const int i = axis % 3 + 1;
    const int j = i % 3 + 1;
    for (auto &x : positions) {
        const real x_i = x[i];
        const real x_j = x[j];
        x[i] = cos(angle) * x_i - sin(angle) * x_j;
        x[j] = sin(angle) * x_i + cos(angle) * x_j;
    }
    return (positions);
}

}  // namespace

TEST_CASE("Test recenter the nucleus") {
    const real tol = 1e-12;  // fm
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    for (const std::string name : {"p", "d", "Au"}) {
        Nucleus test_nucleus(name, ran_gen_ptr, parameter_list);
        test_nucleus.generate_nucleus_3d_configuration();
        const auto centered = get_positions(test_nucleus);
        REQUIRE(
            static_cast<int>(centered.size()) == test_nucleus.get_nucleus_A());
        CHECK(max_mean_position(centered) < tol);

        // recentering undoes a spatial shift and leaves the time unchanged
        const SpatialVec x_shift = {0.5, 3.0, -4.0, 7.0};
        test_nucleus.shift_nucleus(x_shift);
        CHECK(max_mean_position(get_positions(test_nucleus)) > 1.0);
        test_nucleus.recenter_nucleus();
        auto expected = centered;
        for (auto &x : expected) x[0] += x_shift[0];
        const auto recentered = get_positions(test_nucleus);
        CHECK(max_mean_position(recentered) < tol);
        CHECK(max_difference(recentered, expected) < tol);
    }
}

TEST_CASE("Test Woods-Saxon sampling") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    std::cout << "Testing the Woods-Saxon sampling routine..." << std::endl;
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    auto WS_params = test_nucleus.get_woods_saxon_parameters();
    auto a_WS = WS_params[3];
    auto R_WS = WS_params[2];

    const real r_min = 0.0, r_max = 20.0, dr = 0.1;
    const int n_r = static_cast<int>((r_max - r_min) / dr) + 1;
    std::vector<real> r(n_r, 0.);
    std::vector<real> rho_r(n_r, 0.);
    std::vector<real> WS(n_r, 0.);
    real norm_WS = 0.;
    real r_mean_th = 0.;
    for (int i = 0; i < n_r; i++) {
        real r_local = r_min + i * dr;
        const real density =
            r_local * r_local / (exp((r_local - R_WS) / a_WS) + 1.);
        norm_WS += density * dr;
        r_mean_th += r_local * density * dr;
    }

    r_mean_th /= norm_WS;

    int n_samples = 100000;
    // every call samples one radius for each nucleon
    auto weight = 1. / (n_samples * test_nucleus.get_nucleus_A() * dr);
    real r_mean_sampled = 0.;
    for (int i = 0; i < n_samples; i++) {
        std::vector<std::pair<real, real>> r_array;
        test_nucleus.sample_r_from_woods_saxon(r_array);
        REQUIRE(
            static_cast<int>(r_array.size()) == test_nucleus.get_nucleus_A());
        for (unsigned int j = 0; j < r_array.size(); j++) {
            double r_sample = std::get<0>(r_array[j]);
            int idx = static_cast<int>((r_sample - r_min) / dr);
            if (idx >= 0 && idx < n_r) {
                r[idx] += weight * r_sample;
                rho_r[idx] += weight;
                r_mean_sampled += weight * dr * r_sample;
            }
        }
    }
    real sum_th = 0;
    real sum_sampled = 0;
    std::ofstream of("check_Woods_Saxon_sampling.dat");
    of << "# r  WS  Sampled" << std::endl;
    for (int i = 0; i < n_r; i++) {
        real r_mean = r_min + i * dr;
        if (rho_r[i] > 0) {
            r_mean = r[i] / rho_r[i];
        }
        real WS_local =
            r_mean * r_mean / (exp((r_mean - R_WS) / a_WS) + 1.) / norm_WS;
        of << r_mean << "   " << WS_local << "  " << rho_r[i] << std::endl;
        sum_th += WS_local;
        sum_sampled += rho_r[i];
    }
    std::cout << "please check the output file check_Woods_Saxon_sampling.dat"
              << std::endl;
    CHECK(std::abs(sum_th - sum_sampled) / sum_th < 0.001);
    // the sums test the normalization only; the mean radius tests the shape
    CHECK(std::abs(r_mean_th - r_mean_sampled) / r_mean_th < 0.001);
}

TEST_CASE("Test deformed Woods-Saxon sampling") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    std::cout << "Testing the Woods-Saxon deformed sampling routine..."
              << std::endl;
    Nucleus test_nucleus("Zr", ran_gen_ptr, parameter_list);
    test_nucleus.set_woods_saxon_parameters(
        96, 40, 0.17, 0.0, 5.021, 0.524, 0.5, 0.16, 0.0, 1.0, 0, 0, 3);
    auto WS_params = test_nucleus.get_woods_saxon_parameters();
    auto a_WS = WS_params[3];
    auto R_WS = WS_params[2];
    auto beta2 = WS_params[4];
    auto beta3 = WS_params[5];
    auto gamma = WS_params[7];

    const real r_min = 0.0, r_max = 20.0, dr = 0.1;
    const real dct = 0.01, diphi = 0.01;
    const int n_r = static_cast<int>((r_max - r_min) / dr) + 1;
    std::vector<real> r(n_r, 0.);
    std::vector<real> rho_r(n_r, 0.);
    std::vector<real> WS(n_r, 0.);
    real norm_WS = 0.;
    real two_pi = 2. * M_PI;
    for (int i = 0; i < n_r; i++) {
        real r_local = r_min + i * dr;
        for (real iphi = 0.; iphi < two_pi;) {
            for (real ct = -1.; ct < 1.;) {
                real y20 = 0.31539156525252005 * (3.0 * ct * ct - 1.0);
                real y30 = (5.0 * ct * ct * ct - 3.0 * ct) * 0.3731763325901154;
                real y2_2 =
                    0.5462742152960397 * cos(2. * iphi) * (1.0 - ct * ct);
                real R_WS_deformed =
                    R_WS
                    * (1. + beta2 * (cos(gamma) * y20 + sin(gamma) * y2_2)
                       + beta3 * y30);
                norm_WS += r_local * r_local
                           / (exp((r_local - R_WS_deformed) / a_WS) + 1.) * dr
                           * dct * diphi;
                ct = ct + dct;
            }
            iphi = iphi + diphi;
        }
    }
    int n_samples = 1000000;
    auto weight = 1. / (n_samples * dr);
    for (int i = 0; i < n_samples; i++) {
        auto r_sample = test_nucleus.sample_r_from_deformed_woods_saxon();
        int idx = static_cast<int>((r_sample - r_min) / dr);
        if (idx >= 0 && idx < n_r) {
            r[idx] += weight * r_sample;
            rho_r[idx] += weight;
        }
    }
    real sum_th = 0;
    real sum_sampled = 0;
    std::ofstream of("check_deformed_Woods_Saxon_sampling.dat");
    of << "# r  WS  Sampled" << std::endl;
    for (int i = 0; i < n_r; i++) {
        real r_mean = r_min + i * dr;
        if (rho_r[i] > 0) {
            r_mean = r[i] / rho_r[i];
        }
        real WS_local_temp = 0.0;
        for (real iphi = 0.; iphi < two_pi;) {
            for (real ct = -1.; ct < 1.;) {
                real y20 = 0.31539156525252005 * (3.0 * ct * ct - 1.0);
                real y30 = (5.0 * ct * ct * ct - 3.0 * ct) * 0.3731763325901154;
                real y2_2 =
                    0.5462742152960397 * cos(2. * iphi) * (1.0 - ct * ct);
                real R_WS_deformed =
                    R_WS
                    * (1. + beta2 * (cos(gamma) * y20 + sin(gamma) * y2_2)
                       + beta3 * y30);
                WS_local_temp += r_mean * r_mean
                                 / (exp((r_mean - R_WS_deformed) / a_WS) + 1.)
                                 * dct * diphi;
                ct = ct + dct;
            }
            iphi = iphi + diphi;
        }

        real WS_local = WS_local_temp / norm_WS;
        of << r_mean << "   " << WS_local << "  " << rho_r[i] << std::endl;
        sum_th += WS_local;
        sum_sampled += rho_r[i];
    }
    std::cout << "please check the output file "
              << "check_deformed_Woods_Saxon_sampling.dat" << std::endl;
    CHECK(std::abs(sum_th - sum_sampled) / sum_th < 0.001);
}

TEST_CASE("Test deformed nucleus") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus("U", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    CHECK(test_nucleus.get_number_of_nucleons() == 238);
    CHECK(test_nucleus.is_deformed() == true);

    Nucleus test_nucleus1("Au", ran_gen_ptr, parameter_list);
    CHECK(test_nucleus1.is_deformed() == true);
}

TEST_CASE("Test sample a deformed U nucleus") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus("U", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    CHECK(test_nucleus.get_number_of_nucleons() == 238);
    CHECK(test_nucleus.is_deformed() == true);
    test_nucleus.set_deformed(false);
    CHECK(test_nucleus.is_deformed() == false);
    test_nucleus.output_nucleon_positions("test_U_sample.txt");
}

TEST_CASE("Test sampled nuclear density distribution") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    std::cout << "Testing the sampling routine..." << std::endl;
    // Nucleus test_nucleus("Pb", ran_gen_ptr);
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    test_nucleus.set_deformed(false);
    auto WS_params = test_nucleus.get_woods_saxon_parameters();
    auto a_WS = WS_params[3];
    auto R_WS = WS_params[2];

    const real r_min = 0.0, r_max = 20.0, dr = 0.1;
    const int n_r = static_cast<int>((r_max - r_min) / dr) + 1;
    std::vector<real> r(n_r, 0.);
    std::vector<real> rho_r(n_r, 0.);
    std::vector<real> WS(n_r, 0.);
    real norm_WS = 0.;
    for (int i = 0; i < n_r; i++) {
        real r_local = r_min + i * dr;
        norm_WS += r_local * r_local / (exp((r_local - R_WS) / a_WS) + 1.) * dr;
    }

    int n_samples = 10000;
    auto weight = 1. / (n_samples * dr * test_nucleus.get_nucleus_A());
    for (int i = 0; i < n_samples; i++) {
        test_nucleus.generate_nucleus_3d_configuration();
        auto nucleon_list = test_nucleus.get_nucleon_list();
        for (auto const &it : (*nucleon_list)) {
            auto xvec = it->get_x();
            auto r_sample =
                sqrt(xvec[1] * xvec[1] + xvec[2] * xvec[2] + xvec[3] * xvec[3]);
            int idx = static_cast<int>((r_sample - r_min) / dr);
            if (idx >= 0 && idx < n_r) {
                r[idx] += weight * r_sample;
                rho_r[idx] += weight;
            }
        }
    }
    std::ofstream of("check_sampled_nucleon_distribution.dat");
    of << "# Nucleus: " << test_nucleus.get_name() << std::endl;
    of << "# r  WS  Sampled" << std::endl;

    real sum_th = 0;
    real sum_sampled = 0;
    for (int i = 0; i < n_r; i++) {
        real r_mean = r_min + i * dr;
        if (rho_r[i] > 0) {
            r_mean = r[i] / rho_r[i];
        }
        real WS_local =
            r_mean * r_mean / (exp((r_mean - R_WS) / a_WS) + 1.) / norm_WS;
        of << r_mean << "   " << WS_local << "  " << rho_r[i] << std::endl;
        sum_th += WS_local;
        sum_sampled += rho_r[i];
    }

    std::cout << "please check the output file "
              << "check_sampled_nucleon_distribution.dat" << std::endl;
    CHECK(std::abs(sum_th - sum_sampled) / sum_th < 0.001);
}

TEST_CASE("Test get_z_max and get_z_min") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    test_nucleus.accelerate_nucleus(20., 1);
    auto z_max = test_nucleus.get_z_max();
    SpatialVec x_shift = {0.0, 0.0, 0.0, -z_max};
    test_nucleus.shift_nucleus(x_shift);
    for (auto const &it : (*test_nucleus.get_nucleon_list())) {
        auto xvec = it->get_x();
        CHECK(xvec[3] <= 0);
    }
    auto z_min = test_nucleus.get_z_min();
    x_shift = {0.0, 0.0, 0.0, -z_min};
    test_nucleus.shift_nucleus(x_shift);
    for (auto const &it : (*test_nucleus.get_nucleon_list())) {
        auto xvec = it->get_x();
        CHECK(xvec[3] >= 0);
    }
}

TEST_CASE("Test accelerate_nucleus()") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus1("Au", ran_gen_ptr, parameter_list);
    Nucleus test_nucleus2("Pb", ran_gen_ptr, parameter_list);
    test_nucleus1.generate_nucleus_3d_configuration();
    test_nucleus2.generate_nucleus_3d_configuration();
    test_nucleus1.accelerate_nucleus(20., 1);
    test_nucleus2.accelerate_nucleus(20., -1);
    for (auto const &it : (*test_nucleus1.get_nucleon_list())) {
        auto pvec = it->get_p();
        CHECK(pvec[3] / pvec[0] > 0.);
    }
    for (auto const &it : (*test_nucleus2.get_nucleon_list())) {
        auto pvec = it->get_p();
        CHECK(pvec[3] / pvec[0] < 0.);
    }
}

TEST_CASE("Test get_number_of_wounded_nucleons()") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus1("Au", ran_gen_ptr, parameter_list);
    test_nucleus1.generate_nucleus_3d_configuration();
    auto list = test_nucleus1.get_nucleon_list();
    for (auto &it : (*list)) {
        test_nucleus1.add_a_participant(it);
        it->set_wounded(true);
    }
    CHECK(
        test_nucleus1.get_number_of_wounded_nucleons()
        == test_nucleus1.get_nucleus_A());
    // auto nucleon_i = test_nucleus1.get_nucleon(0);
    // nucleon_i->set_wounded(false);
    // CHECK(test_nucleus1.get_number_of_wounded_nucleons()
    //         == (test_nucleus1.get_nucleus_A() - 1));
}

TEST_CASE("Test rotate_nucleus") {
    const real tol = 1e-12;  // fm
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    // a nonzero time checks that rotations act on space only
    test_nucleus.shift_nucleus({0.5, 0.0, 0.0, 0.0});
    const int x_axis = 1, y_axis = 2, z_axis = 3;

    // zero angles leave the nucleus unchanged
    const auto initial = get_positions(test_nucleus);
    test_nucleus.rotate_nucleus_phiOnly(0.);
    test_nucleus.rotate_nucleus(0., 0.);
    test_nucleus.rotate_nucleus_3D(0., 0., 0.);
    CHECK(max_difference(get_positions(test_nucleus), initial) < tol);

    const std::vector<real> angles = {-2.1, 0.4, M_PI / 2., 2.9};
    for (const auto phi : angles) {
        auto before = get_positions(test_nucleus);
        test_nucleus.rotate_nucleus_phiOnly(phi);
        CHECK(
            max_difference(
                get_positions(test_nucleus),
                rotate_about_axis(before, z_axis, phi))
            < tol);

        for (const auto theta : angles) {
            // rotate by theta about y, then by phi about z
            before = get_positions(test_nucleus);
            test_nucleus.rotate_nucleus(phi, theta);
            auto expected = rotate_about_axis(before, y_axis, theta);
            expected = rotate_about_axis(expected, z_axis, phi);
            CHECK(max_difference(get_positions(test_nucleus), expected) < tol);

            for (const auto gamma : angles) {
                // Euler angles: gamma about x, theta about z, phi about x
                before = get_positions(test_nucleus);
                test_nucleus.rotate_nucleus_3D(phi, theta, gamma);
                expected = rotate_about_axis(before, x_axis, gamma);
                expected = rotate_about_axis(expected, z_axis, theta);
                expected = rotate_about_axis(expected, x_axis, phi);
                CHECK(
                    max_difference(get_positions(test_nucleus), expected)
                    < tol);
            }
        }
    }

    // the transverse polarization rotation takes the z axis to +y
    Nucleus test_proton("p", ran_gen_ptr, parameter_list);
    test_proton.generate_nucleus_3d_configuration();
    test_proton.shift_nucleus({0.0, 0.0, 0.0, 1.0});
    test_proton.rotate_nucleus(M_PI / 2., M_PI / 2.);
    CHECK(
        max_difference(get_positions(test_proton), {{0.0, 0.0, 1.0, 0.0}})
        < tol);
}

TEST_CASE("Test sampled valence quark spatial distribution") {
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    std::cout << "Testing the valence quark sampling routine..." << std::endl;
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    const real r_min = 0.0, r_max = 4.0, dr = 0.05;
    const int n_r = static_cast<int>((r_max - r_min) / dr) + 1;
    const real a = 3.87;
    std::vector<real> r(n_r, 0.);
    std::vector<real> rho_r(n_r, 0.);
    std::vector<real> WS(n_r, 0.);
    real norm_WS = 0.;
    for (int i = 0; i < n_r; i++) {
        real r_local = r_min + (i + 0.5) * dr;
        norm_WS += test_nucleus.ExponentialDistribution(a, r_local) * dr;
    }

    int n_samples = 1000000;
    auto weight = 1. / (n_samples * dr);
    for (int i = 0; i < n_samples; i++) {
        auto xvec = test_nucleus.sample_valence_quark_position();
        auto r_sample =
            sqrt(xvec[1] * xvec[1] + xvec[2] * xvec[2] + xvec[3] * xvec[3]);
        int idx = static_cast<int>((r_sample - r_min) / dr);
        if (idx >= 0 && idx < n_r) {
            r[idx] += weight * r_sample;
            rho_r[idx] += weight;
        }
    }
    std::ofstream of("check_sampled_valence_quark_spatial_distribution.dat");
    of << "# r  ExponentialDistribution  Sampled" << std::endl;

    real sum_th = 0;
    real sum_sampled = 0;
    for (int i = 0; i < n_r; i++) {
        real r_mean = r_min + i * dr;
        if (rho_r[i] > 0) {
            r_mean = r[i] / rho_r[i];
        }
        real prob_th =
            test_nucleus.ExponentialDistribution(a, r_mean) / norm_WS;
        sum_th += prob_th;
        sum_sampled += rho_r[i];
    }

    std::cout << "please check the output file "
              << "check_sampled_valence_quark_spatial_distribution.dat"
              << std::endl;
    CHECK(std::abs(sum_th - sum_sampled) / sum_th < 0.01);
}

namespace {

// Wound every nucleon, sample its partons, and check each nucleon's charges.
void check_parton_charges(
    const std::string &nucleus_name, const int baryon_in_junction) {
    const real ecm = 200.;  // GeV
    const real tol = 1e-12;
    Parameters parameter_list;
    parameter_list.set_parameter(
        "ISBaryonInStringJunction", baryon_in_junction);
    std::shared_ptr<RandomUtil::Random> ran_gen_ptr(
        new RandomUtil::Random(-1, 0., 1.));
    Nucleus test_nucleus(nucleus_name, ran_gen_ptr, parameter_list);
    test_nucleus.generate_nucleus_3d_configuration();
    test_nucleus.accelerate_nucleus(ecm, 1);
    // quarks are sampled only inside wounded nucleons
    for (auto &it : (*test_nucleus.get_nucleon_list())) {
        test_nucleus.add_a_participant(it);
    }
    test_nucleus.sample_valence_quarks_inside_nucleons(ecm, 1);
    test_nucleus.add_soft_parton_ball(ecm, 1);

    real total_baryon = 0.0;
    real total_charge = 0.0;
    for (const auto &nucleon : (*test_nucleus.get_nucleon_list())) {
        const auto quark_list = nucleon->get_quark_list();
        REQUIRE(quark_list.size() >= 3);
        real baryon_num = 0.0;
        real charge_num = 0.0;
        real strange_num = 0.0;
        real valence_baryon = 0.0;
        for (unsigned int i = 0; i < quark_list.size(); i++) {
            baryon_num += quark_list[i]->get_baryon();
            charge_num += quark_list[i]->get_charge();
            strange_num += quark_list[i]->get_strange();
            if (i < 3) valence_baryon += quark_list[i]->get_baryon();
        }
        CHECK(std::abs(baryon_num - 1.0) < tol);
        CHECK(std::abs(charge_num - nucleon->get_electric_charge()) < tol);
        CHECK(strange_num == 0.0);
        if (baryon_in_junction == 0) {
            CHECK(std::abs(valence_baryon - 1.0) < tol);
        } else if (quark_list.size() > 3) {
            // the soft parton carries the baryon number; without one, it is
            // assigned to a valence quark
            CHECK(valence_baryon == 0.0);
        }
        total_baryon += baryon_num;
        total_charge += charge_num;
    }
    const int A = test_nucleus.get_nucleus_A();
    const int Z = test_nucleus.get_nucleus_Z();
    CHECK(std::abs(total_baryon - A) < A * tol);
    CHECK(std::abs(total_charge - Z) < A * tol);
}

}  // namespace

TEST_CASE(
    "Test particle baryon, charge & strange number with null string junction "
    "flag") {
    check_parton_charges("p", 0);
    check_parton_charges("Au", 0);
}

TEST_CASE(
    "Test particle baryon, charge & strange number with positive string "
    "junction flag") {
    check_parton_charges("p", 1);
    check_parton_charges("Au", 1);
}

TEST_CASE("Test valence quark flavors match the x samples") {
    auto ran_gen_ptr = std::make_shared<RandomUtil::Random>(23, 0., 1.);
    Parameters parameter_list;
    Nucleus test_nucleus("Au", ran_gen_ptr, parameter_list);
    const real u = 2. / 3.;
    const real d = -1. / 3.;
    // mean x for (neutron, proton) and (d, u)
    real x_sum[2][2] = {{0., 0.}, {0., 0.}};
    int counts[2][2] = {{0, 0}, {0, 0}};
    bool charges_match = true;
    for (int iev = 0; iev < 100; iev++) {
        test_nucleus.generate_nucleus_3d_configuration();
        test_nucleus.accelerate_nucleus(200., 1);
        for (auto &it : (*test_nucleus.get_nucleon_list())) {
            test_nucleus.add_a_participant(it);
        }
        test_nucleus.sample_valence_quarks_inside_nucleons(200., 1);
        for (auto &it : (*test_nucleus.get_nucleon_list())) {
            const int type = static_cast<int>(it->get_electric_charge());
            const std::vector<real> expected = {d, type == 1 ? u : d, u};
            const auto quarks = it->get_quark_list();
            REQUIRE(quarks.size() == 3);
            for (int i = 0; i < 3; i++) {
                const real q = quarks[i]->get_charge();
                charges_match =
                    charges_match && std::abs(q - expected[i]) < 1e-12;
                const int flavor = q > 0. ? 1 : 0;
                x_sum[type][flavor] += quarks[i]->get_pdf_x();
                counts[type][flavor]++;
            }
        }
    }
    CHECK(charges_match);
    // the u valence distribution of the free proton PDF is harder than the d
    // one; the generator uses it for the u and d quarks of both nucleons
    for (int type = 0; type < 2; type++) {
        CHECK(
            x_sum[type][1] / counts[type][1]
            > x_sum[type][0] / counts[type][0] + 0.01);
    }
}

TEST_CASE("Test the dipole has no baryon number") {
    auto ran_gen_ptr = std::make_shared<RandomUtil::Random>(23, 0., 1.);
    Parameters parameter_list;
    parameter_list.set_parameter("ISBaryonInStringJunction", 1);
    Nucleus dipole("dipole", ran_gen_ptr, parameter_list);
    int n_without_soft_parton = 0;
    for (int iev = 0; iev < 200; iev++) {
        dipole.generate_nucleus_3d_configuration();
        dipole.accelerate_nucleus(20., 1);
        dipole.add_a_participant(dipole.get_nucleon(0));
        dipole.sample_valence_quarks_inside_nucleons(20., 1);
        dipole.add_soft_parton_ball(20., 1);
        const auto quarks = dipole.get_nucleon(0)->get_quark_list();
        if (quarks.size() == 2) n_without_soft_parton++;
        for (const auto &q : quarks) CHECK(q->get_baryon() == 0.);
    }
    CHECK(n_without_soft_parton > 0);
}

TEST_CASE("Test the number of valence quark samples matches the tables") {
    auto ran_gen_ptr = std::make_shared<RandomUtil::Random>(23, 0., 1.);
    Parameters parameter_list;
    // do not read in the tables in the constructor
    parameter_list.set_parameter("useQuarks", 0);
    const auto table_size = [](const std::string &filename, int n_quarks) {
        std::ifstream file(
            filename, std::ios::binary | std::ios::ate | std::ios::in);
        REQUIRE(file.good());
        return (
            static_cast<int>(file.tellg())
            / static_cast<int>(n_quarks * sizeof(float)));
    };
    Nucleus proton("p", ran_gen_ptr, parameter_list);
    CHECK(
        proton.readin_valence_quark_samples()
        == std::min(
            table_size("tables/proton_valence_quark_samples.dat", 3),
            table_size("tables/neutron_valence_quark_samples.dat", 3)));
    Nucleus dipole("dipole", ran_gen_ptr, parameter_list);
    CHECK(
        dipole.readin_valence_quark_samples()
        == table_size("tables/dipole_valence_quark_samples.dat", 2));
}
