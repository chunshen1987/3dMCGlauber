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

void set_density(
    MakeDensity &density, const std::vector<real> &row, int neta,
    double baryonRestMass = 0., double shiftFrac = 0.) {
    density.set_3D_grid_info(nx, dx, nx, dx, neta, deta);
    density.setGaussianWidths(0.4, 0.5);
    density.setStringTransShiftFrac(shiftFrac);
    density.setBaryonRestMass(baryonRestMass);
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

std::vector<float> get_eta_profile(
    const std::vector<real> &row, int neta, double baryonRestMass = 0.) {
    const std::string header = "test_ed_etas";
    MakeDensity density;
    set_density(density, row, neta, baryonRestMass);
    density.output_energyDensity_eta_distribution(header, 0);
    auto values = read_floats(header + "_N_" + std::to_string(neta) + ".dat");
    REQUIRE(static_cast<int>(values.size()) == 2 * neta);
    values.erase(values.begin(), values.begin() + neta);
    return (values);
}

// put a baryon charge B at (eta_B, y_B) on the left (side 0) or right end
void set_baryon(
    std::vector<real> &row, int side, real B, real eta_B, real y_B) {
    row[19 + side] = eta_B;
    row[21 + side] = y_B;
    row[23 + side] = B;
}

// normalized Gaussian eta_s profile of a point source, as in MakeDensity
std::vector<double> point_profile(double eta_c, int neta) {
    const double sigma = 0.5;
    std::vector<double> f(neta, 0.);
    double norm = 0.;
    for (int i = -1000; i < neta + 1000; i++) {
        const float eta = -neta * deta / 2. + i * deta;
        const double dis = std::abs(eta - eta_c);
        const double g =
            dis < 5. * sigma ? exp(-dis * dis / (2. * sigma * sigma)) : 0.;
        norm += g * deta;
        if (i >= 0 && i < neta) f[i] = g;
    }
    for (auto &f_i : f) f_i /= norm;
    return (f);
}

const double mN = 0.938;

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

TEST_CASE("Test a baryon takes its rest mass from its string") {
    const int neta = 72;
    // no remnants: the rest mass comes from the string centre
    auto row = make_string(-3.05, 2.55, -2.5, 2., -4., 3.5);
    row[15] = 0.;
    row[16] = 0.;
    const double eta_B = 0.55;
    const double y_B = 0.4;
    set_baryon(row, 1, 1., eta_B, y_B);
    const double Ec =
        row[0]
        * (cosh(row[17]) + cosh(row[18]) - cosh(row[13]) - cosh(row[14]));
    const double EB = mN * cosh(y_B);
    REQUIRE(EB < Ec);

    const auto off = get_eta_profile(row, neta);
    const auto on = get_eta_profile(row, neta, mN);
    const auto fB = point_profile(eta_B, neta);
    double sum_off = 0.;
    double sum_on = 0.;
    for (int i = 0; i < neta; i++) {
        const double expected = (1. - EB / Ec) * off[i] + EB * fB[i];
        CHECK(on[i] == doctest::Approx(expected).epsilon(1e-4));
        sum_off += off[i] * deta;
        sum_on += on[i] * deta;
    }
    CHECK(sum_on == doctest::Approx(sum_off).epsilon(1e-5));
    CHECK(sum_on == doctest::Approx(Ec).epsilon(1e-5));
}

TEST_CASE("Test a baryon takes at most the energy of its string") {
    const int neta = 72;
    // a string with little energy and no remnants, and a baryon of charge
    // -1 (the rest mass uses |B|) at a large rapidity
    auto row = make_string(-1.05, 0.95, -0.5, 0.5, -0.6, 0.6);
    row[15] = 0.;
    row[16] = 0.;
    const double eta_B = -0.65;
    set_baryon(row, 0, -1., eta_B, 3.);
    const double Ec = row[0] * 2. * (cosh(0.6) - cosh(0.5));
    REQUIRE(mN * cosh(3.) > Ec);

    const auto on = get_eta_profile(row, neta, mN);
    const auto fB = point_profile(eta_B, neta);
    double sum_on = 0.;
    for (int i = 0; i < neta; i++) {
        CHECK(on[i] == doctest::Approx(Ec * fB[i]).epsilon(1e-4));
        sum_on += on[i] * deta;
    }
    CHECK(sum_on == doctest::Approx(Ec).epsilon(1e-5));
}

TEST_CASE("Test a baryon at a heavy remnant takes the remnant's energy") {
    const int neta = 72;
    // the baryon sits at the right end, where the remnant has more energy
    // than mN cosh(y_r): the profile is unchanged
    auto row = make_string(-3.05, 2.55, -2.5, 2., -4., 3.5);
    row[16] = 4.;
    set_baryon(row, 1, 1., row[12], row[14]);
    REQUIRE(row[16] * row[0] > mN);
    const auto off = get_eta_profile(row, neta);
    const auto on = get_eta_profile(row, neta, mN);
    for (int i = 0; i < neta; i++) {
        CHECK(on[i] == doctest::Approx(off[i]).epsilon(1e-5).scale(1e-6));
    }
}

// energy and its first transverse moments of the 3D and 2D profiles
struct Moments {
    double E3 = 0., xE3 = 0., yE3 = 0., E2 = 0., xE2 = 0.;
};

Moments get_moments(
    const std::vector<real> &row, int neta, double baryonRestMass,
    double shiftFrac) {
    const auto ed = get_eta_profile(row, neta, baryonRestMass);
    std::vector<float> x, y, eta, ed_3d;
    MakeDensity density;
    set_density(density, row, neta, baryonRestMass, shiftFrac);
    density.compute_energyDensity_3D_distribution(x, y, eta, ed_3d);
    const std::string header = "test_ed2D_xetas_baryon";
    density.output_energyDensity_xeta_distribution(header, 0);
    const auto ed_2d = read_floats(
        header + "_Neta_" + std::to_string(neta) + "_Nx_" + std::to_string(nx)
        + ".dat");
    REQUIRE(static_cast<int>(ed_2d.size()) == 3 * neta * nx);

    Moments m;
    for (int i = 0; i < neta; i++) {
        double sum_3d = 0.;
        double sum_2d = 0.;
        for (int j = 0; j < nx; j++) {
            const double e2 = ed_2d[(2 * neta + i) * nx + j] * dx;
            sum_2d += e2;
            m.xE2 += e2 * x[j] * deta;
            for (int k = 0; k < nx; k++) {
                const double e3 = ed_3d[(i * nx + j) * nx + k] * dx * dx;
                sum_3d += e3;
                m.xE3 += e3 * x[j] * deta;
                m.yE3 += e3 * y[k] * deta;
            }
        }
        // the 3D and 2D profiles integrate to the 1D profile
        const double tol = 1e-3 * std::abs(ed[i]) + 1e-8;
        CHECK(std::abs(sum_3d - ed[i]) < tol);
        CHECK(std::abs(sum_2d - ed[i]) < tol);
        m.E3 += sum_3d * deta;
        m.E2 += sum_2d * deta;
    }
    return (m);
}

TEST_CASE("Test the baryon rest mass is on the string at its eta_s") {
    const int neta = 72;
    // no remnants: the rest mass comes from the string centre, whose
    // transverse position depends on eta_s when shiftFrac > 0
    auto row = make_string(-3.05, 2.55, -2.5, 2., -4., 3.5);
    row[15] = 0.;
    row[16] = 0.;
    row[5] = 0.3;    // x_perp [fm]
    row[6] = -0.2;   // y_perp [fm]
    row[7] = -0.7;   // x_l
    row[8] = 0.4;    // y_l
    row[9] = 1.3;    // x_r
    row[10] = -0.8;  // y_r
    const double eta_B = 1.15;
    set_baryon(row, 1, 1., eta_B, 1.);
    const double Ec =
        total_energy(row) - row[0] * (cosh(row[13]) + cosh(row[14]));
    const double EB = mN * cosh(1.);
    REQUIRE(EB < Ec);

    for (const double shiftFrac : {0., 1.}) {
        CAPTURE(shiftFrac);
        // the centre line at eta_B
        const double frac = (eta_B - row[11]) / (row[12] - row[11]);
        const double xb =
            row[5] + shiftFrac * (0.5 - frac) * (row[7] - row[9]) / 2.;
        const double yb =
            row[6] + shiftFrac * (0.5 - frac) * (row[8] - row[10]) / 2.;

        const auto off = get_moments(row, neta, 0., shiftFrac);
        const auto on = get_moments(row, neta, mN, shiftFrac);
        CHECK(on.E3 == doctest::Approx(Ec).epsilon(1e-4));
        CHECK(on.E2 == doctest::Approx(Ec).epsilon(1e-4));
        // the centre keeps its shape with a factor (1 - EB/Ec), and the
        // baryon source with energy EB is at (xb, yb)
        CHECK(
            on.xE3
            == doctest::Approx((1. - EB / Ec) * off.xE3 + EB * xb)
                   .epsilon(1e-3));
        CHECK(
            on.yE3
            == doctest::Approx((1. - EB / Ec) * off.yE3 + EB * yb)
                   .epsilon(1e-3));
        CHECK(
            on.xE2
            == doctest::Approx((1. - EB / Ec) * off.xE2 + EB * xb)
                   .epsilon(1e-3));
    }
}
