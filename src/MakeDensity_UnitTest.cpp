// Copyright @ Chun Shen 2026

#include "MakeDensity.h"

#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#include "doctest.h"

using MCGlb::MakeDensity;
using MCGlb::real;

namespace {

const double deta = 0.2;
const double dx = 0.2;
const int nx = 40;

std::vector<real> make_string(
    real eta_l, real eta_r, real y_l, real y_r, real y_i_l, real y_i_r) {
    std::vector<real> row(29, 0.);
    row[0] = 0.312;  // mass [GeV]
    row[11] = eta_l;
    row[12] = eta_r;
    row[13] = y_l;
    row[14] = y_r;
    row[15] = 1.;  // both ends have a remnant
    row[16] = 1.;
    row[17] = y_i_l;
    row[18] = y_i_r;
    return (row);
}

double total_energy(const std::vector<real> &row) {
    return (row[0] * (cosh(row[17]) + cosh(row[18])));
}

void set_density(MakeDensity &density, const std::vector<real> &row, int neta) {
    density.set_3D_grid_info(nx, dx, nx, dx, neta, deta);
    density.setGaussianWidths(0.4, 0.5);
    density.setStringTransShiftFrac(0.);
    density.set_QCD_string_output_arr({row});
}

std::vector<float> read_floats(const std::string &filename) {
    std::ifstream file(filename, std::ios::binary);
    std::vector<float> values;
    float value;
    while (file.read(reinterpret_cast<char *>(&value), sizeof(float))) {
        values.push_back(value);
    }
    return (values);
}

std::vector<float> get_eta_profile(const std::vector<real> &row, int neta) {
    const std::string header = "test_ed_etas";
    MakeDensity density;
    set_density(density, row, neta);
    density.output_energyDensity_eta_distribution(header, 0);
    auto values = read_floats(header + "_N_" + std::to_string(neta) + ".dat");
    REQUIRE(static_cast<int>(values.size()) == 2 * neta);
    values.erase(values.begin(), values.begin() + neta);
    return (values);
}

}  // namespace

TEST_CASE("Test energy is conserved for a string inside the grid") {
    const auto row = make_string(-3.05, 2.55, -2.5, 2., -4., 3.5);
    double sum = 0.;
    for (const auto &ed : get_eta_profile(row, 72)) sum += ed * deta;
    CHECK(sum == doctest::Approx(total_energy(row)).epsilon(1e-5));
}

TEST_CASE("Test energy profiles do not depend on the grid size") {
    const int neta = 72;
    const int neta_wide = 200;
    const int shift = (neta_wide - neta) / 2;
    const std::vector<std::vector<real>> rows = {
        make_string(-3.05, 2.55, -2.5, 2., -4., 3.5),
        // right end slightly outside of the grid
        make_string(-3.05, 8.05, -2.5, 7.5, -4., 8.5),
        // both ends more than 5 sigma_eta outside of the grid
        make_string(-10.55, 10.05, -10., 9.5, -11., 10.5),
        // the whole string is outside of the grid
        make_string(10.05, 12.05, 9.5, 11.5, 9., 12.)};
    for (const auto &row : rows) {
        const auto ed = get_eta_profile(row, neta);
        const auto ed_wide = get_eta_profile(row, neta_wide);

        double sum_wide = 0.;
        for (const auto &ed_i : ed_wide) sum_wide += ed_i * deta;
        CHECK(sum_wide == doctest::Approx(total_energy(row)).epsilon(1e-5));

        std::vector<float> x, y, eta, ed_3d;
        MakeDensity density;
        set_density(density, row, neta);
        density.compute_energyDensity_3D_distribution(x, y, eta, ed_3d);
        const std::string header = "test_ed2D_xetas";
        density.output_energyDensity_xeta_distribution(header, 0);
        const auto ed_2d = read_floats(
            header + "_Neta_" + std::to_string(neta) + "_Nx_"
            + std::to_string(nx) + ".dat");
        REQUIRE(static_cast<int>(ed_2d.size()) == 3 * neta * nx);

        for (int i = 0; i < neta; i++) {
            REQUIRE(std::isfinite(ed[i]));
            // the tolerance covers single precision eta and the sharp ends
            const double tol = 1e-4 * std::abs(ed_wide[i + shift]) + 1e-8;
            CHECK(std::abs(ed[i] - ed_wide[i + shift]) < tol);

            // the 3D and 2D profiles integrate to the same eta profile
            double sum_3d = 0.;
            double sum_2d = 0.;
            for (int j = 0; j < nx; j++) {
                sum_2d += ed_2d[(2 * neta + i) * nx + j] * dx;
                for (int k = 0; k < nx; k++) {
                    sum_3d += ed_3d[(i * nx + j) * nx + k] * dx * dx;
                }
            }
            const double tol_int = 1e-3 * std::abs(ed[i]) + 1e-8;
            CHECK(std::abs(sum_3d - ed[i]) < tol_int);
            CHECK(std::abs(sum_2d - ed[i]) < tol_int);
        }
    }
}
