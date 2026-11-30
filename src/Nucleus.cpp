// Copyright @ Chun Shen 2018

#include "Nucleus.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <tuple>
#include <utility>

#include "PhysConsts.h"
#include "eps09.h"

using std::cout;
using std::endl;

namespace MCGlb {

Nucleus::Nucleus(
    std::string nucleus_name, std::shared_ptr<RandomUtil::Random> ran_gen,
    const MCGlb::Parameters &param_in)
    : parameter_list_(param_in) {
    ran_gen_ptr = ran_gen;
    heavyIon_pos_ =
        std::make_shared<std::vector<std::vector<std::vector<float>>>>();
    proton_valence_quark_x_ =
        std::make_shared<std::vector<std::array<float, 3>>>();
    neutron_valence_quark_x_ =
        std::make_shared<std::vector<std::array<float, 3>>>();
    dipole_valence_quark_x_ =
        std::make_shared<std::vector<std::array<float, 2>>>();
    set_nucleus_parameters(nucleus_name);
    deformed_ = true;
    d_min_ = parameter_list_.get_d_min();
    BG_ = parameter_list_.get_BG();
    N_sea_partons_ = parameter_list_.get_N_sea_partons();

    sample_valence_quarks = false;
    if (parameter_list_.get_use_quarks() > 0) {
        sample_valence_quarks = true;
    }
    if (sample_valence_quarks) {
        number_of_valence_quark_samples_ = readin_valence_quark_samples();
    }

    nucleon_configuration_loaded_ = false;
    confFromFile_ = parameter_list_.nucleon_configuration_from_file();
    lightNucleusOption_ = 0;
    if (confFromFile_) {
        lightNucleusOption_ = parameter_list_.getLightNucleusOption();
    }

    baryonInStringJunction_ = parameter_list_.getISBaryonInStringJunction();
    polarizationFlag_ = 0;
    polJz_ = 0;
}

Nucleus::~Nucleus() {
    participant_list_.clear();
    participant_neutron_list.clear();
    participant_proton_list.clear();
    nucleon_list_.clear();
}

std::unique_ptr<Nucleus> Nucleus::clone(
    std::shared_ptr<RandomUtil::Random> ran_gen) {
    // Load the configurations that generate_nucleus_3d_configuration() would
    // read in later, so that the clones share them.
    if ((A_ == 2 && polarizationFlag_ != 0) || (A_ > 2 && confFromFile_)) {
        load_nucleon_configurations();
    }
    std::unique_ptr<Nucleus> copy(new Nucleus(*this));
    copy->ran_gen_ptr = ran_gen;
    copy->nucleon_list_.clear();
    copy->participant_list_.clear();
    copy->participant_proton_list.clear();
    copy->participant_neutron_list.clear();
    return (copy);
}

void Nucleus::set_woods_saxon_parameters(
    int A_in, int Z_in, real rho, real w, real R, real a, real beta2,
    real beta3, real beta4, real gamma, real da, real dR,
    int density_function_type_in) {
    A_ = A_in;
    Z_ = Z_in;
    density_function_type = density_function_type_in;
    setWoodsSaxonParameters(rho, w, R, a, beta2, beta3, beta4, gamma, da, dR);
}

void Nucleus::setWoodsSaxonParameters(
    real rho, real w, real R, real a, real beta2, real beta3, real beta4,
    real gamma, real da, real dR) {
    WS_param_vec[0] = rho;
    WS_param_vec[1] = w;
    WS_param_vec[2] = R;
    WS_param_vec[3] = a;
    WS_param_vec[4] = beta2;
    WS_param_vec[5] = beta3;
    WS_param_vec[6] = beta4;
    WS_param_vec[7] = gamma;
    WS_param_vec[8] = da;
    WS_param_vec[9] = dR;

    if (gamma > 0. && d_min_ > 0.) {
        cout << "[Nucleus]: With a non-zero WS_gamma, we do not support "
             << "a non-zero d_min between nucleon pairs! "
             << "resetting d_min to 0." << endl;
        d_min_ = 0.;
    }
}

void Nucleus::set_nucleus_parameters(std::string nucleus_name) {
    name = nucleus_name;
    if (nucleus_name.compare("p") == 0) {
        set_woods_saxon_parameters(
            1, 1, 0.17, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 3);
    } else if (nucleus_name.compare("dipole") == 0) {
        set_woods_saxon_parameters(
            0, 0, 0.17, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 8);
    } else if (nucleus_name.compare("d") == 0) {
        set_woods_saxon_parameters(
            2, 1, 0.17, 1.18, 1.0, 0.228, 0.0, 0.0, 0.0, 0.0, 0, 0, 8);
    } else if (nucleus_name.compare("He3") == 0) {
        set_woods_saxon_parameters(
            3, 2, 0.17, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 1);
    } else if (nucleus_name.compare("He4") == 0) {
        set_woods_saxon_parameters(4, 2, 0.17, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1);
    } else if (nucleus_name.compare("C") == 0) {
        set_woods_saxon_parameters(
            12, 6, 0.17, 1.403, 2.44, 1.635, 0, 0, 0, 0, 0, 0, 1);
    } else if (nucleus_name.compare("O") == 0) {
        set_woods_saxon_parameters(
            16, 8, 0.17, -0.051, 2.608, 0.513, 0, 0, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Ne20") == 0) {
        // Atomic Data and Nuclear Data Tables, 36, 3, May 1987, 495-536
        set_woods_saxon_parameters(
            20, 10, 0.17, 0.0, 2.8, 0.57, 0, 0, 0, 0, 0, 0, 1);
    } else if (nucleus_name.compare("Ne22") == 0) {
        // Atomic Data and Nuclear Data Tables, 36, 3, May 1987, 495-536
        set_woods_saxon_parameters(
            22, 10, 0.17, 0.0, 2.782, 0.549, 0, 0, 0, 0, 0, 0, 1);
    } else if (nucleus_name.compare("Al") == 0) {
        set_woods_saxon_parameters(
            27, 13, 0.17, 0.0, 3.07, 0.519, 0, 0, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Ar") == 0) {
        set_woods_saxon_parameters(
            40, 18, 0.17, 0, 3.61, 0.516, 0.1668, 0, 0.00695, 0.474393, 0, 0,
            3);
    } else if (nucleus_name.compare("Cu") == 0) {
        set_woods_saxon_parameters(
            63, 29, 0.17, 0.0, 4.163, 0.606, 0.162, 0, 0.006, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Zr") == 0) {
        set_woods_saxon_parameters(
            96, 40, 0.17, 0.0, 5.020, 0.520, 0.06, 0.16, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Ru") == 0) {
        set_woods_saxon_parameters(
            96, 44, 0.17, 0.0, 5.090, 0.460, 0.16, 0, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("In") == 0) {
        set_woods_saxon_parameters(
            115, 49, 0.17, 0.0, 5.35, 0.55, 0, 0, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Xe") == 0) {
        set_woods_saxon_parameters(
            129, 54, 0.17, 0.0, 5.36, 0.590, 0.162, 0, -0.003, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Au") == 0) {
        set_woods_saxon_parameters(
            197, 79, 0.17, 0.0, 6.38, 0.505, -0.13, 0, -0.03, 0, 0, 0, 3);
    } else if (nucleus_name.compare("Pb") == 0) {
        set_woods_saxon_parameters(
            208, 82, 0.17, 0.0, 6.62, 0.546, 0, 0, 0, 0, 0, 0, 3);
    } else if (nucleus_name.compare("U") == 0) {
        set_woods_saxon_parameters(
            238, 92, 0.17, 0.0, 6.874, 0.556, 0.28, 0, 0.093, 0, 0, 0, 3);
    } else {
        cout << "[Error] Unknown_nucleus: " << nucleus_name << endl;
        cout << "Exiting... " << endl;
        exit(1);
    }
}

void Nucleus::generate_nucleus_3d_configuration() {
    if (nucleon_list_.size() > 0) nucleon_list_.clear();

    if (participant_list_.size() > 0) participant_list_.clear();

    if (participant_proton_list.size() > 0) participant_proton_list.clear();

    if (participant_neutron_list.size() > 0) participant_neutron_list.clear();

    int status = 2;
    // sample the nucleons' positions
    if (A_ == 1) {  // p
        SpatialVec x = {0.0};
        MomentumVec p = {PhysConsts::MProton, 0.0, 0.0, 0.0};
        std::shared_ptr<Nucleon> nucleon_ptr(new Nucleon(x, p, ran_gen_ptr));
        nucleon_list_.push_back(std::move(nucleon_ptr));
        status = 0;
    } else if (A_ == 0) {  // dipole
        SpatialVec x = {0.0};
        MomentumVec p = {PhysConsts::MDipole, 0.0, 0.0, 0.0};
        std::shared_ptr<Nucleon> nucleon_ptr(new Nucleon(x, p, ran_gen_ptr));
        nucleon_list_.push_back(std::move(nucleon_ptr));
        status = 0;
        /*
        for (auto const &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        std::cout<<"test output==== "<<x_vec[1]<<std::endl;
        }
        */
    } else if (A_ == 2) {  // deuteron
        if (polarizationFlag_ != 0) {
            status = sample_nucleon_configuration();
            if (status != 0) {
                generate_deuteron_configuration();
                status = 0;
            }
        } else {
            generate_deuteron_configuration();
            status = 0;
        }
    } else if (confFromFile_) {
        status = sample_nucleon_configuration();
    }

    if (status != 0) {
        if (!deformed_) {
            generate_nucleus_configuration_with_woods_saxon();
        } else {
            generate_nucleus_configuration_with_deformed_woods_saxon();
        }
    }

    if (A_ == 0) {
        // assign the dipole
        nucleon_list_[0]->set_electric_charge(0);
        nucleon_list_[0]->set_baryon_number(0);
    } else {
        // assign the proton or neutron identity to the nucleons
        std::vector<int> electric_charges_arr(A_, 0);
        for (int i = 0; i < Z_; i++) electric_charges_arr[i] = 1;
        std::shuffle(
            electric_charges_arr.begin(), electric_charges_arr.end(),
            *ran_gen_ptr->getRanGenerator());
        for (int i = 0; i < A_; i++) {
            nucleon_list_[i]->set_electric_charge(electric_charges_arr[i]);
            nucleon_list_[i]->set_baryon_number(1);
        }
    }

    recenter_nucleus();

    sample_fermi_momentum();

    real phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
    if (polarizationFlag_ == 0) {
        real theta = acos(1. - 2. * ran_gen_ptr->rand_uniform());
        real gamma = 2 * M_PI * ran_gen_ptr->rand_uniform();
        rotate_nucleus_3D(phi, theta, gamma);
    } else if (polarizationFlag_ == 1) {
        // longitudinal polarization only rotates phi randomly
        real theta = 0;
        rotate_nucleus(phi, theta);
    } else if (polarizationFlag_ == 2) {
        // rotate Jz to the positive y-axis
        phi = M_PI / 2;
        real theta = M_PI / 2;
        rotate_nucleus(phi, theta);
    }
}

void Nucleus::recenter_nucleus() {
    // compute the center of mass position and shift it to (0, 0, 0)
    real meanx = 0., meany = 0., meanz = 0.;
    for (auto const &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        meanx += x_vec[1];
        meany += x_vec[2];
        meanz += x_vec[3];
    }

    meanx /= std::max(1., static_cast<real>(A_));
    meany /= std::max(1., static_cast<real>(A_));
    meanz /= std::max(1., static_cast<real>(A_));

    SpatialVec x_shift = {0, -meanx, -meany, -meanz};
    shift_nucleus(x_shift);
}

void Nucleus::shift_nucleus(SpatialVec x_shift) {
    for (auto &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        for (int i = 0; i < 4; i++) x_vec[i] += x_shift[i];
        nucleon_i->set_x(x_vec);
    }
}

void Nucleus::rotate_nucleus_phiOnly(real phi) {
    auto cphi = cos(phi);
    auto sphi = sin(phi);
    for (auto &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        auto x_new = cphi * x_vec[1] - sphi * x_vec[2];
        auto y_new = sphi * x_vec[1] + cphi * x_vec[2];
        auto z_new = x_vec[3];
        x_vec[1] = x_new;
        x_vec[2] = y_new;
        x_vec[3] = z_new;
        nucleon_i->set_x(x_vec);
    }
}

void Nucleus::rotate_nucleus(real phi, real theta) {
    auto cth = cos(theta);
    auto sth = sin(theta);
    auto cphi = cos(phi);
    auto sphi = sin(phi);
    for (auto &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        auto x_new =
            cth * cphi * x_vec[1] - sphi * x_vec[2] + sth * cphi * x_vec[3];
        auto y_new =
            cth * sphi * x_vec[1] + cphi * x_vec[2] + sth * sphi * x_vec[3];
        auto z_new = -sth * x_vec[1] + 0. * x_vec[2] + cth * x_vec[3];
        x_vec[1] = x_new;
        x_vec[2] = y_new;
        x_vec[3] = z_new;
        nucleon_i->set_x(x_vec);
    }
}

void Nucleus::rotate_nucleus_3D(real phi, real theta, real gamma) {
    // rotate the nucleus with the full three solid angles
    // required for tri-axial deformed nuclei
    // https://en.wikipedia.org/wiki/Euler_angles
    auto c1 = cos(phi);
    auto s1 = sin(phi);
    auto c2 = cos(theta);
    auto s2 = sin(theta);
    auto c3 = cos(gamma);
    auto s3 = sin(gamma);
    for (auto &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        auto x_new = c2 * x_vec[1] - c3 * s2 * x_vec[2] + s2 * s3 * x_vec[3];
        auto y_new = c1 * s2 * x_vec[1] + (c1 * c2 * c3 - s1 * s3) * x_vec[2]
                     + (-c3 * s1 - c1 * c2 * s3) * x_vec[3];
        auto z_new = s1 * s2 * x_vec[1] + (c1 * s3 + c2 * c3 * s1) * x_vec[2]
                     + (c1 * c3 - c2 * s1 * s3) * x_vec[3];
        x_vec[1] = x_new;
        x_vec[2] = y_new;
        x_vec[3] = z_new;
        nucleon_i->set_x(x_vec);
    }
}

void Nucleus::sample_fermi_momentum() {
    const real pi2_3 = 3. * M_PI * M_PI;
    for (auto &nucleon_i : nucleon_list_) {
        auto x_vec = nucleon_i->get_x();
        real r = sqrt(
            x_vec[1] * x_vec[1] + x_vec[2] * x_vec[2] + x_vec[3] * x_vec[3]);
        real avgDensity = getAvgWoodsSaxonDensity(r);
        real denFrac = static_cast<real>(Z_) / static_cast<real>(A_);
        if (nucleon_i->get_electric_charge() == 0) denFrac = 1. - denFrac;
        real p_F =
            PhysConsts::HBARC
            * pow(
                pi2_3 * avgDensity * denFrac * ran_gen_ptr->rand_uniform(),
                1. / 3.);
        real phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
        real theta = acos(1. - 2. * ran_gen_ptr->rand_uniform());
        nucleon_i->set_fermi_momentum(
            p_F * sin(theta) * cos(phi), p_F * sin(theta) * sin(phi),
            p_F * cos(theta));
    }
}

void Nucleus::sample_valence_quarks_inside_nucleons(real ecm, int direction) {
    int number_of_quarks = PhysConsts::NumValenceQuark;
    int nucleonType = 0;  // 0: neutron, 1: proton, -1: dipole
    if (A_ == 0) {
        nucleonType = -1;
        number_of_quarks = PhysConsts::NumQuarkinDipole;
    }
    for (auto &nucleon_i : nucleon_list_) {
        if (nucleon_i->is_wounded() && nucleon_i->get_number_of_quarks() == 0) {
            std::vector<real> xQuark;
            if (A_ > 0) {
                nucleonType =
                    static_cast<int>(nucleon_i->get_electric_charge());
            }
            sample_quark_momentum_fraction(
                xQuark, number_of_quarks, nucleonType, nucleon_i->get_mass(),
                ecm);

            // defining quark baryon, charge, and strange numbers
            real b = 0;
            real q = 0;
            real s = 0;

            // define baryon value for first three quarks
            real baryonTri = 1.0 / 3.0;
            if (baryonInStringJunction_) {
                baryonTri = 0.0;
            }
            for (int i = 0; i < number_of_quarks; i++) {
                auto xvec = sample_valence_quark_position();

                // defining base numbers for quark
                b = 0.0;
                s = 0.0;
                if (nucleonType == -1) {
                    // if nucleon is dipole, assign charge based on quark
                    if (i == 0) {
                        q = 2.0 / 3.0;  // u quark
                    } else if (i == 1) {
                        q = -2.0 / 3.0;  // u-bar quark
                    }
                } else {
                    // The flavor order must match the triplets written by
                    // SampleValenceQuarkMetropolis.cpp:
                    // (d, u, u) for protons and (d, d, u) for neutrons
                    b = baryonTri;
                    if (i == 0) {
                        q = -1.0 / 3.0;  // d quark
                    } else if (i == 1) {
                        if (nucleonType == 0) {
                            q = -1.0 / 3.0;  // d quark
                        } else if (nucleonType == 1) {
                            q = 2.0 / 3.0;  // u quark
                        }
                    } else if (i == 2) {
                        q = 2.0 / 3.0;  // u quark
                    }
                }

                std::shared_ptr<Quark> quark_ptr(
                    new Quark(xvec, xQuark[i], b, q, s));
                nucleon_i->push_back_quark(quark_ptr);
            }
            nucleon_i->accelerate_quarks(ecm, direction);
        }
    }
}

void Nucleus::add_soft_parton_ball(real ecm, int direction) {
    real E_rem_min = 0.1;  // GeV
    for (auto &nucleon_i : nucleon_list_) {
        if (nucleon_i->is_wounded() && nucleon_i->get_number_of_quarks() != 0) {
            auto soft_pvec = nucleon_i->get_p();
            auto valence_quark_list = nucleon_i->get_quark_list();
            for (const auto &q_i : valence_quark_list) {
                auto quark_pvec = q_i->get_p();
                for (int i = 0; i < 4; i++) {
                    soft_pvec[i] -= quark_pvec[i];
                }
            }
            real Esoft = soft_pvec[0] - E_rem_min;
            real mq = PhysConsts::MQuarkValence;
            int Nmq = static_cast<int>(Esoft / mq);

            // determine how many sea partons to add
            int N_sea_partons_int = static_cast<int>(N_sea_partons_);
            real N_sea_partons_rem = N_sea_partons_ - N_sea_partons_int;
            if (ran_gen_ptr->rand_uniform() < N_sea_partons_rem) {
                N_sea_partons_int++;
            }
            N_sea_partons_int = std::min(N_sea_partons_int, Nmq);

            if (N_sea_partons_int == 0) {
                // when there is not enough energy to add a soft parton
                // assign the baryon number to a random valence quark hotspot
                // (a dipole has no baryon number)
                if (A_ > 0 && baryonInStringJunction_) {
                    nucleon_i->get_a_valence_quark(/*add_connection=*/false)
                        ->set_baryon(1.0);
                }
                continue;
            }

            Esoft -= N_sea_partons_int * mq;  // subtract the base mass
            std::vector<real> xSoft(N_sea_partons_int + 1, 0.);
            for (int i = 1; i < N_sea_partons_int; i++) {
                xSoft[i] = ran_gen_ptr->rand_uniform();
            }
            xSoft[0] = 0.;
            xSoft[N_sea_partons_int] = 1.;
            std::sort(xSoft.begin(), xSoft.end());

            for (int i = 0; i < N_sea_partons_int; i++) {
                MomentumVec soft_pvec_i = {0., 0., 0., 0.};
                real xSoft_i = xSoft[i + 1] - xSoft[i];
                soft_pvec_i[0] = mq + Esoft * xSoft_i;

                // assuming the soft parton ball has valence quark mass
                // only add a soft parton when the leftover energy is
                // larger than mq
                real rapidity = direction * acosh(soft_pvec_i[0] / mq);
                soft_pvec_i[3] = mq * sinh(rapidity);

                // if nucleon is proton or neutron, define a gluon with
                // a baryon charge
                real b = 0.0;
                real q = 0.0;
                real s = 0.0;
                if (A_ > 0 && i == 0 && baryonInStringJunction_) {
                    // if the baryon number is assigned to string junction
                    b = 1.0;
                }
                auto xvec = sample_valence_quark_position();
                std::shared_ptr<Quark> quark_ptr(
                    new Quark(xvec, soft_pvec_i, b, q, s));
                quark_ptr->set_rapidity(rapidity);
                nucleon_i->push_back_quark(quark_ptr);
            }
        }
    }
}

void Nucleus::generate_deuteron_configuration() {
    // sample the distance between the two nucleons
    real r_dis = get_inverse_CDF_hulthen_function(ran_gen_ptr->rand_uniform());
    // sample the solid angles
    real phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
    real theta = acos(1. - 2. * ran_gen_ptr->rand_uniform());

    // calculate the spatial poisition in the center of mass frame
    real x = 0.5 * r_dis * sin(theta) * cos(phi);
    real y = 0.5 * r_dis * sin(theta) * sin(phi);
    real z = 0.5 * r_dis * cos(theta);
    SpatialVec x_1 = {0.0, x, y, z};
    SpatialVec x_2 = {0.0, -x, -y, -z};
    MomentumVec p_1 = {PhysConsts::MProton, 0.0, 0.0, 0.0};
    MomentumVec p_2 = p_1;

    std::shared_ptr<Nucleon> nucleon1_ptr(new Nucleon(x_1, p_1, ran_gen_ptr));
    nucleon1_ptr->set_electric_charge(1.);
    nucleon_list_.push_back(std::move(nucleon1_ptr));
    std::shared_ptr<Nucleon> nucleon2_ptr(new Nucleon(x_2, p_2, ran_gen_ptr));
    nucleon2_ptr->set_electric_charge(0.);
    nucleon_list_.push_back(std::move(nucleon2_ptr));
}

real Nucleus::get_inverse_CDF_hulthen_function(real y) const {
    if (y < 0. || y > 1.) {
        cout << "[Error]: Glauber::get_inverse_CDF_hulthen_function: "
             << "input y < 0 or y > 1, y = " << y << endl;
        cout << "can not find the value from inverse CDF!" << endl;
        exit(1);
    }
    real x_min = 0.0;
    real x_max = 100.0;
    real y_max = hulthen_function_CDF(x_max);
    real abs_tol = 1e-8;
    while (y > y_max) {
        x_max += 100.0;
        y_max = hulthen_function_CDF(x_max);
    }
    real x_mid = (x_min + x_max) / 2.;
    real y_mid = hulthen_function_CDF(x_mid);
    while (fabs(y - y_mid) > abs_tol) {
        if (y > y_mid) {
            x_min = x_mid;
        } else {
            x_max = x_mid;
        }
        x_mid = (x_min + x_max) / 2.;
        y_mid = hulthen_function_CDF(x_mid);
    }
    return (x_mid);
}

real Nucleus::hulthen_function_CDF(real r) const {
    real alpha = 0.228;
    real beta = 1.18;
    real c = alpha * beta * (alpha + beta) / ((alpha - beta) * (alpha - beta));
    real res =
        (2. * c
         * (2. * exp(-r * (alpha + beta)) / (alpha + beta)
            - 1. / 2. * exp(-2. * alpha * r) / alpha
            - 1. / 2. * exp(-2. * beta * r) / beta + 1. / (2. * alpha)
            + 1. / (2. * beta) - 2. / (alpha + beta)));
    return (res);
}

int Nucleus::readin_valence_quark_samples() {
    std::stringstream of_p_name, of_n_name, of_dipole_name;
    int size;
    if (A_ > 0) {
        // for nucleon or nucleus
        of_p_name << "tables/proton_valence_quark_samples";
        of_n_name << "tables/neutron_valence_quark_samples";
        if (A_ == 197) {
            of_p_name << "_NPDFAu.dat";
            of_n_name << "_NPDFAu.dat";
        } else if (A_ == 208) {
            of_p_name << "_NPDFPb.dat";
            of_n_name << "_NPDFPb.dat";
        } else {
            of_p_name << ".dat";
            of_n_name << ".dat";
        }
        std::ifstream of_p_test(of_p_name.str().c_str(), std::ios::binary);
        std::ifstream of_n_test(of_n_name.str().c_str(), std::ios::binary);
        if (!of_p_test.good() || !of_n_test.good()) {
            std::cout << "Generating files " << of_p_name.str() << " and "
                      << of_n_name.str() << std::endl;
            std::stringstream command;
            command << "./Metropolis.e " << A_;
            system_status_ = std::system(command.str().c_str());
        } else {
            of_p_test.close();
            of_n_test.close();
        }

        std::ifstream of_p(of_p_name.str().c_str(), std::ios::binary);
        std::ifstream of_n(of_n_name.str().c_str(), std::ios::binary);
        if (!of_p.good() || !of_n.good()) {
            std::cout << "Can not generate " << of_p_name.str() << " or/and "
                      << of_n_name.str() << std::endl;
            std::cout << "Please check, exiting ... " << std::endl;
            exit(1);
        }
        while (!of_p.eof()) {
            std::array<float, 3> x_array;
            for (int ii = 0; ii < 3; ii++) {
                float temp = 0.;
                of_p.read(reinterpret_cast<char *>(&temp), sizeof(float));
                x_array[ii] = temp;
            }
            proton_valence_quark_x_->push_back(x_array);
        }
        of_p.close();
        while (!of_n.eof()) {
            std::array<float, 3> x_array;
            for (int ii = 0; ii < 3; ii++) {
                float temp = 0.;
                of_n.read(reinterpret_cast<char *>(&temp), sizeof(float));
                x_array[ii] = temp;
            }
            neutron_valence_quark_x_->push_back(x_array);
        }
        of_n.close();
        size = std::min(
            proton_valence_quark_x_->size(), neutron_valence_quark_x_->size());
    } else {
        // for dipole
        of_dipole_name << "tables/dipole_valence_quark_samples.dat";
        std::ifstream of_dipole_test(
            of_dipole_name.str().c_str(), std::ios::binary);
        if (!of_dipole_test.good()) {
            std::cout << "Generating files " << of_dipole_name.str()
                      << std::endl;
            std::stringstream command;
            command << "./Metropolis_for_dipole.e ";
            system_status_ = std::system(command.str().c_str());
        } else {
            of_dipole_test.close();
        }
        std::ifstream of_dipole(of_dipole_name.str().c_str(), std::ios::binary);
        if (!of_dipole.good()) {
            std::cout << "Can not generate " << of_dipole_name.str()
                      << std::endl;
            std::cout << "Please check, exiting ... " << std::endl;
            exit(1);
        }
        while (!of_dipole.eof()) {
            std::array<float, 2> x_array;
            for (int ii = 0; ii < 2; ii++) {
                float temp = 0.;
                of_dipole.read(reinterpret_cast<char *>(&temp), sizeof(float));
                x_array[ii] = temp;
            }
            dipole_valence_quark_x_->push_back(x_array);
        }
        of_dipole.close();
        size = dipole_valence_quark_x_->size();
    }
    return (size);
}

void Nucleus::readin_nucleon_positions() {
    std::cout << "read in nucleon positions for Nucleus: " << name << "  "
              << std::flush;
    std::string filename;
    if (A_ == 2) {
        if (polarizationFlag_ == 0) {
            std::cout << "[Warning]: No configuration file for Nucleus: "
                      << name << std::endl;
            std::cout << "Generate configuration with Hulthen distribution"
                      << std::endl;
            return;
        }
        filename = "tables/DeuteronPol0Configs.bin.in";
        if (std::abs(polJz_) == 1)
            filename = "tables/DeuteronPolpm1Configs.bin.in";
    } else if (A_ == 3) {  // he3 or t
        filename = "tables/He3.bin.in";
        if (lightNucleusOption_ == 0) {
            filename = "tables/He3.bin.in";
        } else if (lightNucleusOption_ == 1) {
            filename = "tables/triton.bin.in";
        }
    } else if (A_ == 4) {  // he4
        filename = "tables/He4.bin.in";
    } else if (A_ == 12) {  // carbon
        filename = "tables/C12_VMC.bin.in";
        if (lightNucleusOption_ == 0) {
            filename = "tables/C12_VMC.bin.in";
        } else if (lightNucleusOption_ == 1) {
            filename = "tables/C12_alphaCluster.bin.in";
        }
    } else if (A_ == 16) {  // oxygen 16
        filename = "tables/O16_VMC.bin.in";
        if (lightNucleusOption_ == 0) {
            filename = "tables/O16_VMC.bin.in";
        } else if (lightNucleusOption_ == 1) {
            filename = "tables/O16_alphaCluster.bin.in";
        } else if (lightNucleusOption_ == 2) {
            filename = "tables/O16_PGCM_clustered_dmin0.bin.in";
        } else if (lightNucleusOption_ == 3) {
            filename = "tables/O16_PGCM_uniform_dmin0.bin.in";
        } else if (lightNucleusOption_ == 4) {
            filename = "tables/O16_NLEFT_dmin0.5fm_positiveweights.bin.in";
        } else if (lightNucleusOption_ == 5) {
            filename = "tables/O16_NLEFT_dmin0.5fm_negativeweights.bin.in";
        }
    } else if (A_ == 20) {  // Neon 20
        // to be consistent with the O16 options
        filename = "tables/Ne20_PGCM_clustered_dmin0.bin.in";
        if (lightNucleusOption_ == 2) {
            filename = "tables/Ne20_PGCM_clustered_dmin0.bin.in";
        } else if (lightNucleusOption_ == 3) {
            filename = "tables/Ne20_PGCM_uniform_dmin0.bin.in";
        } else if (lightNucleusOption_ == 4) {
            filename = "tables/Ne20_NLEFT_dmin0.5fm_positiveweights.bin.in";
        } else if (lightNucleusOption_ == 5) {
            filename = "tables/Ne20_NLEFT_dmin0.5fm_negativeweights.bin.in";
        }
    } else if (A_ == 22) {  // Neon 22
        filename = "tables/Ne22_NLEFT.bin.in";
        if (lightNucleusOption_ == 3) {
            filename = "tables/Ne22_PGCM.bin.in";
        } else if (lightNucleusOption_ == 4) {
            filename = "tables/Ne22_NLEFT.bin.in";
        }
    } else if (A_ == 40) {  // Ar
        filename = "tables/Ar40_VMC.bin.in";
        if (lightNucleusOption_ == 0) {
            filename = "tables/Ar40_VMC.bin.in";
        } else if (lightNucleusOption_ == 3) {
            filename = "tables/Ar40_PGCM.bin.in";
        } else if (lightNucleusOption_ == 4) {
            // to be consistent with the O16 options
            filename = "tables/Ar40_NLEFT.bin.in";
        }
    } else if (A_ == 197) {  // Au
        filename = "tables/Au197.bin.in";
    } else if (A_ == 208) {  // Pb
        filename = "tables/Pb208.bin.in";
    } else {
        std::cout << "[Warning]: No configuration file for Nucleus: " << name
                  << std::endl;
        std::cout << "Generate configuration with Wood-Saxon distribution"
                  << std::endl;
        return;
    }
    std::cout << " fileName: " << filename << " " << std::flush;
    std::ifstream input(filename.c_str(), std::ios::binary);
    if (!input.good()) {
        std::cout << "Configuration file not found!" << std::endl;
        std::cout << "Please check file: " << filename << std::endl;
        exit(1);
    }

    int Nentry = 3;
    if (A_ == 197 || A_ == 208) Nentry = 4;

    while (true) {
        std::vector<std::vector<float>> conf_i;
        for (int i = 0; i < A_; i++) {
            std::vector<float> nucleon_i;
            for (int j = 0; j < Nentry; j++) {
                float temp;
                input.read(reinterpret_cast<char *>(&temp), sizeof(float));
                nucleon_i.push_back(temp);
            }
            if (Nentry == 3) {
                if (i < Z_)
                    nucleon_i.push_back(1.);
                else
                    nucleon_i.push_back(0.);
            }
            conf_i.push_back(nucleon_i);
        }
        if (input.eof()) break;
        heavyIon_pos_->push_back(conf_i);
    }
    input.close();
    std::cout << heavyIon_pos_->size() << " configrations." << std::endl;
}

void Nucleus::load_nucleon_configurations() {
    if (!nucleon_configuration_loaded_) {
        readin_nucleon_positions();
        nucleon_configuration_loaded_ = true;
    }
}

int Nucleus::sample_nucleon_configuration() {
    // This function samples the spatial configuration for triton
    load_nucleon_configurations();
    if (heavyIon_pos_->size() == 0) return (2);
    const int num_configuration = heavyIon_pos_->size();
    const int rand_num =
        static_cast<int>(ran_gen_ptr->rand_uniform() * num_configuration);
    const auto &conf_i = (*heavyIon_pos_)[rand_num];
    for (int iA = 0; iA < A_; iA++) {
        SpatialVec x_i = {0.0, conf_i[iA][0], conf_i[iA][1], conf_i[iA][2]};
        MomentumVec p_i = {PhysConsts::MProton, 0.0, 0.0, 0.0};

        std::shared_ptr<Nucleon> nucleon_i_ptr(
            new Nucleon(x_i, p_i, ran_gen_ptr));
        nucleon_i_ptr->set_electric_charge(conf_i[iA][3]);
        nucleon_list_.push_back(std::move(nucleon_i_ptr));
    }
    return (0);
}

void Nucleus::sample_r_from_woods_saxon(
    std::vector<std::pair<real, real>> &r_array) const {
    real a_WS_p = WS_param_vec[3];
    real a_WS_n = WS_param_vec[3] + WS_param_vec[8];
    real R_WS_p = WS_param_vec[2];
    real R_WS_n = WS_param_vec[2] + WS_param_vec[9];
    for (int i = 0; i < Z_; i++) {
        real rmaxCut = R_WS_p + 10. * a_WS_p;
        real r = 0.;
        do {
            r = rmaxCut * pow(ran_gen_ptr->rand_uniform(), 1.0 / 3.0);
        } while (ran_gen_ptr->rand_uniform()
                 > fermi_distribution(r, R_WS_p, a_WS_p));
        r_array.push_back(std::make_pair(r, 1));
    }

    for (int i = Z_; i < A_; i++) {
        real rmaxCut = R_WS_n + 10. * a_WS_n;
        real r = 0.;
        do {
            r = rmaxCut * pow(ran_gen_ptr->rand_uniform(), 1.0 / 3.0);
        } while (ran_gen_ptr->rand_uniform()
                 > fermi_distribution(r, R_WS_n, a_WS_n));
        r_array.push_back(std::make_pair(r, 0));
    }
}

real Nucleus::sample_r_from_deformed_woods_saxon() const {
    real a_WS = WS_param_vec[3];
    real R_WS = WS_param_vec[2];
    real beta2 = WS_param_vec[4];
    real beta3 = WS_param_vec[5];
    real beta4 = WS_param_vec[6];
    real gamma = WS_param_vec[7];
    real rmaxCut = R_WS + 10. * a_WS;
    real R_WS_theta = R_WS;
    real r = 0.;
    do {
        r = rmaxCut * pow(ran_gen_ptr->rand_uniform(), 1.0 / 3.0);
        real costheta = 1.0 - 2.0 * ran_gen_ptr->rand_uniform();
        real phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
        real y20 = spherical_harmonics(2, costheta);
        real y30 = spherical_harmonics(3, costheta);
        real y40 = spherical_harmonics(4, costheta);
        real y2_2 = spherical_harmonics_Y22(22, costheta, phi);
        R_WS_theta = R_WS
                     * (1.0 + beta2 * (cos(gamma) * y20 + sin(gamma) * y2_2)
                        + beta3 * y30 + beta4 * y40);
    } while (ran_gen_ptr->rand_uniform()
             > fermi_distribution(r, R_WS_theta, a_WS));
    return (r);
}

void Nucleus::sample_r_and_costheta_from_deformed_woods_saxon(
    std::vector<std::array<real, 4>> &nucleonPos_array) const {
    real a_WS_p = WS_param_vec[3];
    real a_WS_n = WS_param_vec[3] + WS_param_vec[8];
    real R_WS_p = WS_param_vec[2];
    real R_WS_n = WS_param_vec[2] + WS_param_vec[9];
    real beta2 = WS_param_vec[4];
    real beta3 = WS_param_vec[5];
    real beta4 = WS_param_vec[6];
    real gamma = WS_param_vec[7];
    for (int i = 0; i < Z_; i++) {
        real rmaxCut = R_WS_p + 10. * a_WS_p;
        real R_WS_theta = R_WS_p;
        real r, costheta, phi;
        do {
            r = rmaxCut * pow(ran_gen_ptr->rand_uniform(), 1.0 / 3.0);
            costheta = 1.0 - 2.0 * ran_gen_ptr->rand_uniform();
            phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
            real y20 = spherical_harmonics(2, costheta);
            real y30 = spherical_harmonics(3, costheta);
            real y40 = spherical_harmonics(4, costheta);
            real y2_2 = spherical_harmonics_Y22(22, costheta, phi);
            R_WS_theta = R_WS_p
                         * (1.0 + beta2 * (cos(gamma) * y20 + sin(gamma) * y2_2)
                            + beta3 * y30 + beta4 * y40);
        } while (ran_gen_ptr->rand_uniform()
                 > fermi_distribution(r, R_WS_theta, a_WS_p));
        std::array<real, 4> sample_i = {r, costheta, phi, 1.};
        nucleonPos_array.push_back(sample_i);
    }

    for (int i = Z_; i < A_; i++) {
        real rmaxCut = R_WS_n + 10. * a_WS_n;
        real R_WS_theta = R_WS_n;
        real r, costheta, phi;
        do {
            r = rmaxCut * pow(ran_gen_ptr->rand_uniform(), 1.0 / 3.0);
            costheta = 1.0 - 2.0 * ran_gen_ptr->rand_uniform();
            phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
            real y20 = spherical_harmonics(2, costheta);
            real y30 = spherical_harmonics(3, costheta);
            real y40 = spherical_harmonics(4, costheta);
            real y2_2 = spherical_harmonics_Y22(22, costheta, phi);
            R_WS_theta = R_WS_n
                         * (1.0 + beta2 * (cos(gamma) * y20 + sin(gamma) * y2_2)
                            + beta3 * y30 + beta4 * y40);
        } while (ran_gen_ptr->rand_uniform()
                 > fermi_distribution(r, R_WS_theta, a_WS_n));
        std::array<real, 4> sample_i = {r, costheta, phi, 0.};
        nucleonPos_array.push_back(sample_i);
    }
}

void Nucleus::generate_nucleus_configuration_with_woods_saxon() {
    std::vector<std::pair<real, real>> r_array;
    sample_r_from_woods_saxon(r_array);
    std::sort(r_array.begin(), r_array.end());

    std::vector<real> x_array(A_, 0.), y_array(A_, 0.), z_array(A_, 0.);
    const real d_min_sq = d_min_ * d_min_;
    for (unsigned int i = 0; i < r_array.size(); i++) {
        real r_i = std::get<0>(r_array[i]);
        int reject_flag = 0;
        int iter = 0;
        real x_i, y_i, z_i;
        do {
            iter++;
            reject_flag = 0;
            real phi = 2. * M_PI * ran_gen_ptr->rand_uniform();
            real theta = acos(1. - 2. * ran_gen_ptr->rand_uniform());
            x_i = r_i * sin(theta) * cos(phi);
            y_i = r_i * sin(theta) * sin(phi);
            z_i = r_i * cos(theta);
            for (int j = i - 1; j >= 0; j--) {
                real r_j = std::get<0>(r_array[j]);
                if ((r_i - r_j) * (r_i - r_j) > d_min_sq) break;
                real dsq =
                    ((x_i - x_array[j]) * (x_i - x_array[j])
                     + (y_i - y_array[j]) * (y_i - y_array[j])
                     + (z_i - z_array[j]) * (z_i - z_array[j]));
                if (dsq < d_min_sq) {
                    reject_flag = 1;
                    break;
                }
            }
        } while (reject_flag == 1 && iter < 100);
        // if (iter == 100) {
        //     cout << "[Warning] can not find configuration : "
        //          << "r[i] = " << r_i << ", r[i-1] = " << r_array[i-1] <<
        //          endl;
        // }
        x_array[i] = x_i;
        y_array[i] = y_i;
        z_array[i] = z_i;
    }
    for (unsigned int i = 0; i < r_array.size(); i++) {
        SpatialVec x_in = {0.0, x_array[i], y_array[i], z_array[i]};
        MomentumVec p_in = {PhysConsts::MProton, 0.0, 0.0, 0.0};
        std::shared_ptr<Nucleon> nucleon_ptr(
            new Nucleon(x_in, p_in, ran_gen_ptr));
        nucleon_ptr->set_electric_charge(std::get<1>(r_array[i]));
        nucleon_list_.push_back(std::move(nucleon_ptr));
    }
    set_nucleons_momentum_with_collision_energy(0.0);
}

void Nucleus::generate_nucleus_configuration_with_deformed_woods_saxon() {
    std::vector<std::array<real, 4>> nucleonPos_array;
    sample_r_and_costheta_from_deformed_woods_saxon(nucleonPos_array);
    std::sort(nucleonPos_array.begin(), nucleonPos_array.end());

    std::vector<real> x_array(A_, 0.), y_array(A_, 0.), z_array(A_, 0.);
    const real d_min_sq = d_min_ * d_min_;
    for (int i = 0; i < A_; i++) {
        const real r_i = nucleonPos_array[i][0];
        const real theta_i = acos(nucleonPos_array[i][1]);
        real phi_i = nucleonPos_array[i][2];
        int reject_flag = 0;
        int iter = 0;
        real x_i, y_i, z_i;
        do {
            iter++;
            reject_flag = 0;
            x_i = r_i * sin(theta_i) * cos(phi_i);
            y_i = r_i * sin(theta_i) * sin(phi_i);
            z_i = r_i * cos(theta_i);
            for (int j = i - 1; j >= 0; j--) {
                const real r_j = nucleonPos_array[j][0];
                if ((r_i - r_j) * (r_i - r_j) > d_min_sq) break;
                real dsq =
                    ((x_i - x_array[j]) * (x_i - x_array[j])
                     + (y_i - y_array[j]) * (y_i - y_array[j])
                     + (z_i - z_array[j]) * (z_i - z_array[j]));
                if (dsq < d_min_sq) {
                    reject_flag = 1;
                    break;
                }
            }
            phi_i = 2. * M_PI * ran_gen_ptr->rand_uniform();
        } while (reject_flag == 1 && iter < 100);
        // if (iter == 100) {
        //     cout << "[Warning] can not find configuration : "
        //          << "r[i] = " << r_i << ", r[i-1] = " << r_array[i-1] <<
        //          endl;
        // }
        x_array[i] = x_i;
        y_array[i] = y_i;
        z_array[i] = z_i;
    }
    for (int i = 0; i < A_; i++) {
        SpatialVec x_in = {0.0, x_array[i], y_array[i], z_array[i]};
        MomentumVec p_in = {PhysConsts::MProton, 0.0, 0.0, 0.0};
        std::shared_ptr<Nucleon> nucleon_ptr(
            new Nucleon(x_in, p_in, ran_gen_ptr));
        nucleon_ptr->set_electric_charge(nucleonPos_array[i][3]);
        nucleon_list_.push_back(std::move(nucleon_ptr));
    }
    set_nucleons_momentum_with_collision_energy(0.0);
}

real Nucleus::fermi_distribution(real r, real R_WS, real a_WS) const {
    real f = 1. / (1. + exp((r - R_WS) / (a_WS + 1e-16)));
    return (f);
}

real Nucleus::getAvgWoodsSaxonDensity(real r) const {
    const real rho_0 = WS_param_vec[0];  // 1/fm^3
    real density =
        rho_0 * fermi_distribution(r, WS_param_vec[2], WS_param_vec[3]);
    return (density);  // 1/fm^3
}

real Nucleus::spherical_harmonics(int l, real ct) const {
    // Currently assuming m=0 and available for Y_{20} and Y_{40}
    // "ct" is cos(theta)
    assert(l == 2 || l == 3 || l == 4);

    real ylm = 0.0;
    if (l == 2) {
        ylm = 3.0 * ct * ct - 1.0;
        ylm *= 0.31539156525252005;  // pow(5.0/16.0/M_PI,0.5);
    } else if (l == 3) {
        ylm = 5.0 * ct * ct * ct;
        ylm -= 3.0 * ct;
        ylm *= 0.3731763325901154;  // pow(7.0/16.0/M_PI,0.5);
    } else if (l == 4) {
        ylm = 35.0 * ct * ct * ct * ct;
        ylm -= 30.0 * ct * ct;
        ylm += 3.0;
        ylm *= 0.10578554691520431;  // 3.0/16.0/pow(M_PI,0.5);
    }
    return (ylm);
}

real Nucleus::spherical_harmonics_Y22(int l, real ct, real phi) const {
    // Y2,2
    // "ct" is cos(theta)
    assert(l == 22);

    real ylm = 0.0;
    ylm = 1.0 - ct * ct;
    ylm *= cos(2. * phi);
    ylm *= 0.5462742152960397;  // sqrt(2*15)/4/pow(2*M_PI,0.5);
    return (ylm);
}

void Nucleus::accelerate_nucleus(real ecm, int direction) {
    const real mass = nucleon_list_[0]->get_mass();
    assert(ecm > 2. * mass);
    real beam_rapidity = direction * acosh(ecm / (2. * mass));
    set_nucleons_momentum_with_collision_energy(beam_rapidity);
    lorentz_contraction(cosh(beam_rapidity));
}

void Nucleus::lorentz_contraction(real gamma) {
    for (auto &it : nucleon_list_) {
        auto xvec = it->get_x();
        xvec[3] /= gamma;
        it->set_x(xvec);
    }

    if (sample_valence_quarks) {
        for (auto &it : nucleon_list_) it->lorentz_contraction(gamma);
    }
}

void Nucleus::set_nucleons_momentum_with_collision_energy(real beam_rapidity) {
    for (auto &it : nucleon_list_) {
        auto mass = it->get_mass();
        MomentumVec p = {
            mass * cosh(beam_rapidity), 0.0, 0.0, mass * sinh(beam_rapidity)};
        it->set_p(p);
        it->set_remnant_p(p);
    }
}

real Nucleus::get_z_min() const {
    real z_min = 100;
    for (auto const &it : nucleon_list_) {
        auto xvec = it->get_x();
        if (xvec[3] < z_min) z_min = xvec[3];
    }
    return (z_min);
}

real Nucleus::get_z_max() const {
    real z_max = -100;
    for (auto const &it : nucleon_list_) {
        auto xvec = it->get_x();
        if (xvec[3] > z_max) z_max = xvec[3];
    }
    return (z_max);
}

void Nucleus::output_nucleon_positions(std::string filename) const {
    std::ofstream of(filename, std::ofstream::out);
    of << "# Nucleus name: " << name << std::endl;
    of << "# x (fm)  y (fm)  z (fm)  rapidity  electric_charge" << std::endl;
    for (auto const &it : nucleon_list_) {
        auto x_vec = it->get_x();
        auto p_vec = it->get_p();
        real rapidity =
            0.5 * log((p_vec[0] + p_vec[3]) / (p_vec[0] - p_vec[3]));
        of << std::scientific << std::setw(10) << std::setprecision(6)
           << x_vec[1] << "  " << x_vec[2] << "  " << x_vec[3] << "  "
           << rapidity << "  " << it->get_electric_charge() << std::endl;
    }
    of.close();
}

void Nucleus::sample_quark_momentum_fraction(
    std::vector<real> &xQuark, const int number_of_quarks,
    const int nucleonType, const real mass, const real ecm) const {
    if (!sample_valence_quarks) {
        for (int i = 0; i < number_of_quarks; i++) {
            xQuark.push_back(1. / number_of_quarks);
        }
        return;
    }

    const real mq = PhysConsts::MQuarkValence;
    const real ybeam = acosh(ecm / (2. * mass));
    real total_energy = 0.;
    real E_proton = mass * cosh(ybeam);
    do {
        auto sample_idx = static_cast<int>(
            ran_gen_ptr->rand_uniform() * number_of_valence_quark_samples_);
        xQuark.clear();
        if (nucleonType == 1) {
            for (int i = 0; i < number_of_quarks; i++)
                xQuark.push_back((*proton_valence_quark_x_)[sample_idx][i]);
        } else if (nucleonType == 0) {
            for (int i = 0; i < number_of_quarks; i++)
                xQuark.push_back((*neutron_valence_quark_x_)[sample_idx][i]);
        } else if (nucleonType == -1) {
            for (int i = 0; i < number_of_quarks; i++)
                xQuark.push_back((*dipole_valence_quark_x_)[sample_idx][i]);
        }
        total_energy = 0.;
        for (int i = 0; i < number_of_quarks; i++) {
            real rap_local = asinh(xQuark[i] * mass / mq * sinh(ybeam));
            real E_local = mq * cosh(rap_local);
            total_energy += E_local;
        }
    } while (total_energy > E_proton);
}

SpatialVec Nucleus::sample_valence_quark_position() const {
    // sample Gaussian distribution for the valence quark position
    // determine x,y,z coordinates of the quark (relative to the nucleon)

    real BG = sqrt(BG_) * PhysConsts::HBARC;
    real x = ran_gen_ptr->rand_normal(0., BG);
    real y = ran_gen_ptr->rand_normal(0., BG);
    real z = ran_gen_ptr->rand_normal(0., BG);

    SpatialVec xq = {0.0, x, y, z};
    return (xq);
}

real Nucleus::ExponentialDistribution(const real a, const real r) const {
    // a = \sqrt{12}/R_p = 3.87, with R_p = 0.895
    // from http://journals.aps.org/rmp/pdf/10.1103/RevModPhys.77.1
    return (r * r * exp(-a * r));
}

}  // namespace MCGlb
