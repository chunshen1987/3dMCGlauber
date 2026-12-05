// Copyright @ Chun Shen 2022

#include "MakeDensity.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace MCGlb {

void MakeDensity::compute_string_eta_profiles(
    const double eta_l, const double eta_r, const double y_l, const double y_r,
    std::vector<float> &feC_arr, std::vector<float> &feL_arr,
    std::vector<float> &feR_arr, double &feCNorm, double &feLNorm,
    double &feRNorm) const {
    const double two_sigma_eta_sq = 2. * sigma_eta_ * sigma_eta_;
    const double sigmaDisEta = 5. * sigma_eta_;

    // The norms cover the full range of the string, including the part outside
    // the output grid, so that the energy outside is not put inside the grid.
    int iMin = 0;
    int iMax = gridNeta_ - 1;
    if (std::isfinite(eta_l) && std::isfinite(eta_r)) {
        const double etaLow = std::min(eta_l, eta_r) - sigmaDisEta;
        const double etaHigh = std::max(eta_l, eta_r) + sigmaDisEta;
        iMin = std::min(
            iMin, static_cast<int>(
                      std::floor((etaLow + gridEtaSize_ / 2.) / gridDeta_)));
        iMax = std::max(
            iMax, static_cast<int>(
                      std::ceil((etaHigh + gridEtaSize_ / 2.) / gridDeta_)));
    }

    feCNorm = 0.;
    feLNorm = 0.;
    feRNorm = 0.;
    for (int i = iMin; i <= iMax; i++) {
        const float eta = -gridEtaSize_ / 2. + i * gridDeta_;
        float feC = 0.;
        float feL = 0.;
        float feR = 0.;
        if (eta > eta_l && eta < eta_r) {
            double y_eta =
                (y_l + (y_r - y_l) / (eta_r - eta_l) * (eta - eta_l));
            feC = cosh(y_eta);
        } else if (eta > eta_r && (eta - eta_r) < sigmaDisEta) {
            double dis = eta - eta_r;
            feC = exp(-dis * dis / two_sigma_eta_sq) * cosh(y_r);
        } else if (eta < eta_l && (eta_l - eta) < sigmaDisEta) {
            double dis = std::abs(eta - eta_l);
            feC = exp(-dis * dis / two_sigma_eta_sq) * cosh(y_l);
        }
        double etaDis = std::abs(eta - eta_r);
        if (etaDis < sigmaDisEta) {
            feR = exp(-etaDis * etaDis / two_sigma_eta_sq) * cosh(y_r);
        }
        etaDis = std::abs(eta - eta_l);
        if (etaDis < sigmaDisEta) {
            feL = exp(-etaDis * etaDis / two_sigma_eta_sq) * cosh(y_l);
        }
        feCNorm += feC;
        feLNorm += feL;
        feRNorm += feR;
        if (i >= 0 && i < gridNeta_) {
            feC_arr[i] = feC;
            feL_arr[i] = feL;
            feR_arr[i] = feR;
        }
    }
    feCNorm *= gridDeta_;
    feLNorm *= gridDeta_;
    feRNorm *= gridDeta_;
}

void MakeDensity::compute_point_eta_profile(
    const double eta_c, std::vector<float> &f_arr, double &fNorm) const {
    const double two_sigma_eta_sq = 2. * sigma_eta_ * sigma_eta_;
    const double sigmaDisEta = 5. * sigma_eta_;
    int iMin = 0;
    int iMax = gridNeta_ - 1;
    if (std::isfinite(eta_c)) {
        iMin = std::min(
            iMin, static_cast<int>(std::floor(
                      (eta_c - sigmaDisEta + gridEtaSize_ / 2.) / gridDeta_)));
        iMax = std::max(
            iMax, static_cast<int>(std::ceil(
                      (eta_c + sigmaDisEta + gridEtaSize_ / 2.) / gridDeta_)));
    }
    fNorm = 0.;
    for (int i = iMin; i <= iMax; i++) {
        const float eta = -gridEtaSize_ / 2. + i * gridDeta_;
        const double etaDis = std::abs(eta - eta_c);
        float f = 0.;
        if (etaDis < sigmaDisEta) {
            f = exp(-etaDis * etaDis / two_sigma_eta_sq);
        }
        fNorm += f;
        if (i >= 0 && i < gridNeta_) f_arr[i] = f;
    }
    fNorm *= gridDeta_;
}

void MakeDensity::string_transverse_position(
    const std::vector<real> &row, const double eta, double &xT,
    double &yT) const {
    const double eta_l = row[11];
    const double eta_r = row[12];
    double etaFrac = (eta - eta_l) / (eta_r - eta_l + 1e-16);
    etaFrac = std::max(0., std::min(1., etaFrac));
    xT =
        (row[5]
         + stringTransverseShiftFrac_ * (0.5 - etaFrac) * (row[7] - row[9])
               / 2.);
    yT =
        (row[6]
         + stringTransverseShiftFrac_ * (0.5 - etaFrac) * (row[8] - row[10])
               / 2.);
}

MakeDensity::StringEnergies MakeDensity::split_string_energy(
    const std::vector<real> &row) const {
    const double mass = row[0];
    const double y_l = row[13];
    const double y_r = row[14];
    StringEnergies e;
    e.C = mass * (cosh(row[17]) + cosh(row[18]) - cosh(y_l) - cosh(y_r));
    e.L = row[15] * mass * cosh(y_l);
    e.R = row[16] * mass * cosh(y_r);
    e.BL = 0.;
    e.BR = 0.;
    if (baryonRestMass_ <= 0.) return (e);

    // take up to need from the source, never leaving it negative
    const auto take = [](double &source, double &need) {
        const double t = std::max(0., std::min(source, need));
        source -= t;
        need -= t;
        return (t);
    };
    const double B_l = row[23];
    if (B_l != 0.) {
        double need = std::abs(B_l) * baryonRestMass_ * cosh(row[21]);
        e.BL += take(e.L, need);
        e.BL += take(e.C, need);
        e.BL += take(e.R, need);
    }
    const double B_r = row[24];
    if (B_r != 0.) {
        double need = std::abs(B_r) * baryonRestMass_ * cosh(row[22]);
        e.BR += take(e.R, need);
        e.BR += take(e.C, need);
        e.BR += take(e.L, need);
    }
    return (e);
}

void MakeDensity::compute_energyDensity_3D_distribution(
    std::vector<float> &x_arr, std::vector<float> &y_arr,
    std::vector<float> &eta_arr, std::vector<float> &ed_arr) const {
    // compute the 3D local energy density profile in (x, y, eta_s)
    x_arr.clear();
    y_arr.clear();
    eta_arr.clear();
    ed_arr.clear();
    x_arr.resize(gridNx_, 0.);
    y_arr.resize(gridNy_, 0.);
    eta_arr.resize(gridNeta_, 0.);
    ed_arr.resize(gridNx_ * gridNy_ * gridNeta_, 0.);

    std::vector<float> feC_arr(gridNeta_, 0.);
    std::vector<float> feL_arr(gridNeta_, 0.);
    std::vector<float> feR_arr(gridNeta_, 0.);
    std::vector<float> fb_arr(gridNeta_, 0.);
    for (int i = 0; i < gridNx_; i++) {
        x_arr[i] = -gridXSize_ / 2. + i * gridDx_;
    }
    for (int i = 0; i < gridNy_; i++) {
        y_arr[i] = -gridYSize_ / 2. + i * gridDy_;
    }
    for (int i = 0; i < gridNeta_; i++) {
        eta_arr[i] = -gridEtaSize_ / 2. + i * gridDeta_;
    }

    double two_sigma_x_sq = 2. * sigma_x_ * sigma_x_;
    double sigmaDisXsq = 25. * sigma_x_ * sigma_x_;
    double normX = 1. / (2. * M_PI * sigma_x_ * sigma_x_);
    for (auto &string_i : QCD_string_output_arr_) {
        double xPerpC = string_i[5];
        double yPerpC = string_i[6];
        double xPerpL = string_i[7];
        double yPerpL = string_i[8];
        double xPerpR = string_i[9];
        double yPerpR = string_i[10];
        double eta_l = string_i[11];
        double eta_r = string_i[12];
        double y_l = string_i[13];
        double y_r = string_i[14];
        const auto energies = split_string_energy(string_i);
        double Estring = energies.C;
        double EremL = energies.L;
        double EremR = energies.R;

        double feCNorm, feLNorm, feRNorm;
        compute_string_eta_profiles(
            eta_l, eta_r, y_l, y_r, feC_arr, feL_arr, feR_arr, feCNorm, feLNorm,
            feRNorm);

        // sources of the baryon rest mass, at the baryon's position
        // (eta_s_baryon, on the string's centre line)
        const double EbaryonLR[2] = {energies.BL, energies.BR};
        for (int side = 0; side < 2; side++) {
            const double Eb = EbaryonLR[side];
            if (Eb <= 0.) continue;
            double fbNorm;
            compute_point_eta_profile(string_i[19 + side], fb_arr, fbNorm);
            double xb, yb;
            string_transverse_position(string_i, string_i[19 + side], xb, yb);
            for (int i = 0; i < gridNx_; i++) {
                for (int j = 0; j < gridNy_; j++) {
                    double rDisSq =
                        ((x_arr[i] - xb) * (x_arr[i] - xb)
                         + (y_arr[j] - yb) * (y_arr[j] - yb));
                    if (rDisSq >= sigmaDisXsq) continue;
                    double fx = normX * exp(-rDisSq / two_sigma_x_sq);
                    for (int k = 0; k < gridNeta_; k++) {
                        ed_arr[getIdx3D(i, j, k)] +=
                            Eb / fbNorm * fb_arr[k] * fx;
                    }
                }
            }
        }

        for (int k = 0; k < gridNeta_; k++) {
            double etaFrac = (eta_arr[k] - eta_l) / (eta_r - eta_l + 1e-16);
            etaFrac = std::max(0., std::min(1., etaFrac));
            double xT =
                (xPerpC
                 + stringTransverseShiftFrac_ * (0.5 - etaFrac)
                       * (xPerpL - xPerpR) / 2.);
            double yT =
                (yPerpC
                 + stringTransverseShiftFrac_ * (0.5 - etaFrac)
                       * (yPerpL - yPerpR) / 2.);
            for (int i = 0; i < gridNx_; i++) {
                for (int j = 0; j < gridNy_; j++) {
                    int idx = getIdx3D(i, j, k);
                    double rDisSq =
                        ((x_arr[i] - xT) * (x_arr[i] - xT)
                         + (y_arr[j] - yT) * (y_arr[j] - yT));
                    double fx = 0.;
                    if (rDisSq < sigmaDisXsq) {
                        fx = normX * exp(-rDisSq / two_sigma_x_sq);
                    }
                    ed_arr[idx] += (Estring / feCNorm * feC_arr[k]
                                    + EremL / feLNorm * feL_arr[k]
                                    + EremR / feRNorm * feR_arr[k])
                                   * fx;
                }
            }
        }
    }
}

double MakeDensity::compute_transverse_area() const {
    double x_o = 0.;
    double y_o = 0.;
    int Nstring = QCD_string_output_arr_.size();
    for (auto &string_i : QCD_string_output_arr_) {
        double xPerpC = string_i[5];
        double yPerpC = string_i[6];
        x_o += xPerpC;
        y_o += yPerpC;
    }
    x_o /= Nstring;
    y_o /= Nstring;

    double x_RMS = 0.;
    double y_RMS = 0.;
    for (auto &string_i : QCD_string_output_arr_) {
        double xPerpC = string_i[5];
        double yPerpC = string_i[6];
        x_RMS += (xPerpC - x_o) * (xPerpC - x_o);
        y_RMS += (yPerpC - y_o) * (yPerpC - y_o);
    }
    x_RMS = std::sqrt(x_RMS / Nstring) + sigma_x_;
    y_RMS = std::sqrt(y_RMS / Nstring) + sigma_x_;
    double area = M_PI * x_RMS * y_RMS;
    return area;
}

void MakeDensity::computeTATB(
    std::vector<float> &x_arr, std::vector<float> &y_arr,
    std::vector<float> &TA_arr, std::vector<float> &TB_arr) const {
    // compute the nuclear thickness function TA and TB from participant list
    x_arr.clear();
    y_arr.clear();
    TA_arr.clear();
    TB_arr.clear();
    x_arr.resize(gridNx_, 0.);
    y_arr.resize(gridNy_, 0.);
    TA_arr.resize(gridNx_ * gridNy_, 0.);
    TB_arr.resize(gridNx_ * gridNy_, 0.);

    for (int i = 0; i < gridNx_; i++) {
        x_arr[i] = -gridXSize_ / 2. + i * gridDx_;
    }
    for (int i = 0; i < gridNy_; i++) {
        y_arr[i] = -gridYSize_ / 2. + i * gridDy_;
    }

    double two_sigma_x_sq = 2. * sigma_x_ * sigma_x_;
    double sigmaDisXsq = 25. * sigma_x_ * sigma_x_;
    double normX = 1. / (2. * M_PI * sigma_x_ * sigma_x_);
    for (auto &part_i : participantList_) {
        real xT = part_i[1];
        real yT = part_i[2];
        real dir = part_i[4];
        for (int i = 0; i < gridNx_; i++) {
            for (int j = 0; j < gridNy_; j++) {
                int idx = getIdx3D(i, j, 0);
                double rDisSq =
                    ((x_arr[i] - xT) * (x_arr[i] - xT)
                     + (y_arr[j] - yT) * (y_arr[j] - yT));
                double fx = 0.;
                if (rDisSq < sigmaDisXsq) {
                    fx = normX * exp(-rDisSq / two_sigma_x_sq);
                }
                if (dir > 0) {
                    TA_arr[idx] += fx;
                } else {
                    TB_arr[idx] += fx;
                }
            }
        }
    }
}

void MakeDensity::outputTATBEccentricity(
    std::string filenameHeader, const int eventId) const {
    std::vector<float> x_arr, y_arr, TA_arr, TB_arr;
    computeTATB(x_arr, y_arr, TA_arr, TB_arr);

    const int Nconfig = 6;
    std::vector<float> eccnReal(Nconfig * orderMax_, 0.);
    std::vector<float> eccnImag(Nconfig * orderMax_, 0.);
    std::vector<float> eccnNorm(Nconfig * orderMax_, 0.);

    std::vector<int> rPow(orderMax_, 3);
    for (int i = 1; i < orderMax_; i++) {
        rPow[i] = i + 1;
    }
    for (int iconfig = 0; iconfig < Nconfig; iconfig++) {
        double x_o = 0.;
        double y_o = 0.;
        double norm = 0.;
        std::vector<float> ed_arr(gridNx_ * gridNy_, 0.);
        for (int i = 0; i < gridNx_; i++) {
            for (int j = 0; j < gridNy_; j++) {
                int idxEd = getIdx3D(i, j, 0);
                if (iconfig == 0) {
                    ed_arr[idxEd] = TA_arr[idxEd] + TB_arr[idxEd];
                } else if (iconfig == 1) {
                    ed_arr[idxEd] = sqrt(TA_arr[idxEd] * TB_arr[idxEd]);
                } else if (iconfig == 2) {
                    ed_arr[idxEd] = pow(TA_arr[idxEd] * TB_arr[idxEd], 2. / 3.);
                } else if (iconfig == 3) {
                    ed_arr[idxEd] = TA_arr[idxEd] * TB_arr[idxEd];
                } else if (iconfig == 4) {
                    ed_arr[idxEd] = TA_arr[idxEd];
                } else if (iconfig == 5) {
                    ed_arr[idxEd] = TB_arr[idxEd];
                }
                x_o += x_arr[i] * ed_arr[idxEd];
                y_o += y_arr[j] * ed_arr[idxEd];
                norm += ed_arr[idxEd];
            }
        }
        x_o /= norm;
        y_o /= norm;
        for (int i = 0; i < gridNx_; i++) {
            double x_i = x_arr[i] - x_o;
            for (int j = 0; j < gridNy_; j++) {
                double y_j = y_arr[j] - y_o;
                int idxEd = getIdx3D(i, j, 0);
                double rperp = sqrt(x_i * x_i + y_j * y_j);
                double phi = atan2(y_j, x_i);
                for (int ii = 0; ii < orderMax_; ii++) {
                    int idxEcc = ii * Nconfig + iconfig;
                    int iorder = ii + 1;
                    double weight = pow(rperp, rPow[ii]) * ed_arr[idxEd];
                    eccnNorm[idxEcc] += weight;
                    eccnReal[idxEcc] += weight * cos(iorder * phi);
                    eccnImag[idxEcc] += weight * sin(iorder * phi);
                }
            }
        }
    }

    // "-" sign to align the eccentricity vector with the short-axis
    for (unsigned idx = 0; idx < eccnNorm.size(); idx++) {
        eccnReal[idx] /= -eccnNorm[idx];
        eccnImag[idx] /= -eccnNorm[idx];
    }

    // output results
    std::ios_base::openmode modes;
    if (eventId == 0) {
        modes = std::ios::out | std::ios::binary;
    } else {
        modes = std::ios::app | std::ios::binary;
    }

    for (int iorder = 1; iorder <= orderMax_; iorder++) {
        std::ofstream outFile;
        std::stringstream fileNameDressed;
        fileNameDressed << filenameHeader << "_" << iorder << "_TATB_Nconfig_"
                        << Nconfig << ".dat";
        outFile.open(fileNameDressed.str().c_str(), modes);
        for (int i = 0; i < Nconfig; i++) {
            int idx = (iorder - 1) * Nconfig + i;
            outFile.write((char *)&(eccnReal[idx]), sizeof(float));
        }
        for (int i = 0; i < Nconfig; i++) {
            int idx = (iorder - 1) * Nconfig + i;
            outFile.write((char *)&(eccnImag[idx]), sizeof(float));
        }
        outFile.close();
    }
}

void MakeDensity::output_eccentricity(
    std::string filenameHeader, const int eventId, const int outputMode) const {
    std::vector<float> x_arr, y_arr, eta_arr, ed_arr;
    compute_energyDensity_3D_distribution(x_arr, y_arr, eta_arr, ed_arr);
    std::vector<float> eccnReal(gridNeta_ * orderMax_, 0.);
    std::vector<float> eccnImag(gridNeta_ * orderMax_, 0.);
    std::vector<float> eccnNorm(gridNeta_ * orderMax_, 0.);

    std::vector<int> rPow(orderMax_, 3);
    for (int i = 1; i < orderMax_; i++) {
        rPow[i] = i + 1;
    }

    for (int k = 0; k < gridNeta_; k++) {
        double x_o = 0.;
        double y_o = 0.;
        double norm = 1e-16;
        for (int i = 0; i < gridNx_; i++) {
            for (int j = 0; j < gridNy_; j++) {
                int idxEd = getIdx3D(i, j, k);
                x_o += x_arr[i] * ed_arr[idxEd];
                y_o += y_arr[j] * ed_arr[idxEd];
                norm += ed_arr[idxEd];
            }
        }
        x_o /= norm;
        y_o /= norm;
        for (int i = 0; i < gridNx_; i++) {
            double x_i = x_arr[i] - x_o;
            for (int j = 0; j < gridNy_; j++) {
                double y_j = y_arr[j] - y_o;
                int idxEd = getIdx3D(i, j, k);
                double rperp = sqrt(x_i * x_i + y_j * y_j);
                double phi = atan2(y_j, x_i);
                for (int ii = 0; ii < orderMax_; ii++) {
                    int idxEcc = ii * gridNeta_ + k;
                    int iorder = ii + 1;
                    double weight = pow(rperp, rPow[ii]) * ed_arr[idxEd];
                    eccnNorm[idxEcc] += weight;
                    eccnReal[idxEcc] += weight * cos(iorder * phi);
                    eccnImag[idxEcc] += weight * sin(iorder * phi);
                }
            }
        }
    }

    // "-" sign to align the eccentricity vector with the short-axis
    for (unsigned idx = 0; idx < eccnNorm.size(); idx++) {
        eccnReal[idx] /= -(eccnNorm[idx] + 1e-16);
        eccnImag[idx] /= -(eccnNorm[idx] + 1e-16);
    }

    // output results
    std::ios_base::openmode modes;
    if (eventId == 0) {
        modes = std::ios::out | std::ios::binary;
    } else {
        modes = std::ios::app | std::ios::binary;
    }

    if (outputMode == 0) {
        for (int iorder = 1; iorder <= orderMax_; iorder++) {
            std::ofstream outFile;
            std::stringstream fileNameDressed;
            fileNameDressed << filenameHeader << "_" << iorder << "_Neta_"
                            << gridNeta_ << ".dat";
            outFile.open(fileNameDressed.str().c_str(), modes);
            if (eventId == 0) {
                for (int i = 0; i < gridNeta_; i++) {
                    outFile.write((char *)&(eta_arr[i]), sizeof(float));
                }
            }
            for (int i = 0; i < gridNeta_; i++) {
                int idx = (iorder - 1) * gridNeta_ + i;
                outFile.write((char *)&(eccnReal[idx]), sizeof(float));
            }
            for (int i = 0; i < gridNeta_; i++) {
                int idx = (iorder - 1) * gridNeta_ + i;
                outFile.write((char *)&(eccnImag[idx]), sizeof(float));
            }
            outFile.close();
        }
    } else {
        std::ofstream outFile;
        std::stringstream fileNameDressed;
        fileNameDressed << filenameHeader << "_Neta_" << gridNeta_ << ".dat";
        outFile.open(fileNameDressed.str().c_str(), std::ios::out);
        for (int i = 0; i < gridNeta_; i++) {
            outFile << std::scientific << std::setprecision(5) << eta_arr[i]
                    << "   ";
            for (int iorder = 1; iorder <= orderMax_; iorder++) {
                int idx = (iorder - 1) * gridNeta_ + i;
                outFile << std::scientific << std::setprecision(5)
                        << eccnReal[idx] << "   " << eccnImag[idx] << "   ";
            }
            outFile << std::endl;
        }
        outFile.close();
    }
}

void MakeDensity::output_energyDensity_3d(
    std::string filenameHeader, const int eventId) const {
    std::vector<float> x_arr, y_arr, eta_arr, ed_arr;
    compute_energyDensity_3D_distribution(x_arr, y_arr, eta_arr, ed_arr);
    // output results
    std::ios_base::openmode modes;
    if (eventId == 0) {
        modes = std::ios::out | std::ios::binary;
    } else {
        modes = std::ios::app | std::ios::binary;
    }

    std::ofstream outFile;
    std::stringstream fileNameDressed;
    fileNameDressed << filenameHeader << "_Neta_" << gridNeta_ << "_Nx_"
                    << gridNx_ << "_Ny_" << gridNy_ << ".dat";
    outFile.open(fileNameDressed.str().c_str(), modes);
    if (eventId == 0) {
        for (int i = 0; i < gridNeta_; i++) {
            for (int j = 0; j < gridNx_; j++) {
                for (int k = 0; k < gridNy_; k++) {
                    outFile.write((char *)&(eta_arr[i]), sizeof(float));
                }
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            for (int j = 0; j < gridNx_; j++) {
                for (int k = 0; k < gridNy_; k++) {
                    outFile.write((char *)&(x_arr[j]), sizeof(float));
                }
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            for (int j = 0; j < gridNx_; j++) {
                for (int k = 0; k < gridNy_; k++) {
                    outFile.write((char *)&(y_arr[k]), sizeof(float));
                }
            }
        }
    }
    for (int i = 0; i < gridNeta_ * gridNx_ * gridNy_; i++) {
        outFile.write((char *)&(ed_arr[i]), sizeof(float));
    }
    outFile.close();
}

void MakeDensity::output_energyDensity_xeta_distribution(
    std::string filename, const int eventId) const {
    // compute the 2D local energy density profile in (x, eta_s)
    std::vector<float> eta_arr(gridNeta_, 0.);
    std::vector<float> x_arr(gridNx_, 0.);
    std::vector<float> ed_arr(gridNx_ * gridNeta_, 0.);

    std::vector<float> feC_arr(gridNeta_, 0.);
    std::vector<float> feL_arr(gridNeta_, 0.);
    std::vector<float> feR_arr(gridNeta_, 0.);
    std::vector<float> fb_arr(gridNeta_, 0.);
    for (int i = 0; i < gridNeta_; i++) {
        eta_arr[i] = -gridEtaSize_ / 2. + i * gridDeta_;
    }
    for (int i = 0; i < gridNx_; i++) {
        x_arr[i] = -gridXSize_ / 2. + i * gridDx_;
    }

    double two_sigma_x_sq = 2. * sigma_x_ * sigma_x_;
    double sigmaDisX = 5. * sigma_x_;
    double normX = 1. / (sqrt(2. * M_PI) * sigma_x_);
    for (auto &string_i : QCD_string_output_arr_) {
        double xPerpC = string_i[5];
        double xPerpL = string_i[7];
        double xPerpR = string_i[9];
        double eta_l = string_i[11];
        double eta_r = string_i[12];
        double y_l = string_i[13];
        double y_r = string_i[14];
        const auto energies = split_string_energy(string_i);
        double Estring = energies.C;
        double EremL = energies.L;
        double EremR = energies.R;

        double feCNorm, feLNorm, feRNorm;
        compute_string_eta_profiles(
            eta_l, eta_r, y_l, y_r, feC_arr, feL_arr, feR_arr, feCNorm, feLNorm,
            feRNorm);

        for (int i = 0; i < gridNeta_; i++) {
            double etaFrac = (eta_arr[i] - eta_l) / (eta_r - eta_l + 1e-16);
            etaFrac = std::max(0., std::min(1., etaFrac));
            for (int j = 0; j < gridNx_; j++) {
                int idx = i * gridNx_ + j;
                double xT =
                    (xPerpC
                     + stringTransverseShiftFrac_ * (0.5 - etaFrac)
                           * (xPerpL - xPerpR) / 2.);
                double xDis = std::abs(x_arr[j] - xT);
                double fx = 0.;
                if (xDis < sigmaDisX) {
                    fx = normX * exp(-xDis * xDis / two_sigma_x_sq);
                }
                ed_arr[idx] += (Estring / feCNorm * feC_arr[i]
                                + EremL / feLNorm * feL_arr[i]
                                + EremR / feRNorm * feR_arr[i])
                               * fx;
            }
        }

        // sources of the baryon rest mass, at the baryon's position
        const double EbaryonLR[2] = {energies.BL, energies.BR};
        for (int side = 0; side < 2; side++) {
            const double Eb = EbaryonLR[side];
            if (Eb <= 0.) continue;
            double fbNorm;
            compute_point_eta_profile(string_i[19 + side], fb_arr, fbNorm);
            double xb, yb;
            string_transverse_position(string_i, string_i[19 + side], xb, yb);
            for (int j = 0; j < gridNx_; j++) {
                double xDis = std::abs(x_arr[j] - xb);
                if (xDis >= sigmaDisX) continue;
                double fx = normX * exp(-xDis * xDis / two_sigma_x_sq);
                for (int i = 0; i < gridNeta_; i++) {
                    ed_arr[i * gridNx_ + j] += Eb / fbNorm * fb_arr[i] * fx;
                }
            }
        }
    }

    // output results
    std::ios_base::openmode modes;
    if (eventId == 0) {
        modes = std::ios::out | std::ios::binary;
    } else {
        modes = std::ios::app | std::ios::binary;
    }

    std::ofstream outFile;
    std::stringstream fileNameDressed;
    fileNameDressed << filename << "_Neta_" << gridNeta_ << "_Nx_" << gridNx_
                    << ".dat";
    outFile.open(fileNameDressed.str().c_str(), modes);
    if (eventId == 0) {
        for (int i = 0; i < gridNeta_; i++) {
            for (int j = 0; j < gridNx_; j++) {
                outFile.write((char *)&(eta_arr[i]), sizeof(float));
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            for (int j = 0; j < gridNx_; j++) {
                outFile.write((char *)&(x_arr[j]), sizeof(float));
            }
        }
    }
    for (int i = 0; i < gridNeta_ * gridNx_; i++) {
        outFile.write((char *)&(ed_arr[i]), sizeof(float));
    }
    outFile.close();
}

void MakeDensity::output_energyDensity_eta_distribution(
    std::string filename, const int eventId, const int outputMode) const {
    // compute the local energy density profile
    std::vector<float> eta_arr(gridNeta_, 0.);
    std::vector<float> ed_arr(gridNeta_, 0.);
    std::vector<float> feC_arr(gridNeta_, 0.);
    std::vector<float> feL_arr(gridNeta_, 0.);
    std::vector<float> feR_arr(gridNeta_, 0.);
    std::vector<float> fb_arr(gridNeta_, 0.);
    for (int i = 0; i < gridNeta_; i++) {
        eta_arr[i] = -gridEtaSize_ / 2. + i * gridDeta_;
    }

    for (auto &string_i : QCD_string_output_arr_) {
        double eta_l = string_i[11];
        double eta_r = string_i[12];
        double y_l = string_i[13];
        double y_r = string_i[14];
        const auto energies = split_string_energy(string_i);
        double Estring = energies.C;
        double EremL = energies.L;
        double EremR = energies.R;

        double feCNorm, feLNorm, feRNorm;
        compute_string_eta_profiles(
            eta_l, eta_r, y_l, y_r, feC_arr, feL_arr, feR_arr, feCNorm, feLNorm,
            feRNorm);

        for (int i = 0; i < gridNeta_; i++) {
            ed_arr[i] +=
                (Estring / feCNorm * feC_arr[i] + EremL / feLNorm * feL_arr[i]
                 + EremR / feRNorm * feR_arr[i]);
        }

        // sources of the baryon rest mass, at eta_s of the baryon
        const double EbaryonLR[2] = {energies.BL, energies.BR};
        for (int side = 0; side < 2; side++) {
            const double Eb = EbaryonLR[side];
            if (Eb <= 0.) continue;
            double fbNorm;
            compute_point_eta_profile(string_i[19 + side], fb_arr, fbNorm);
            for (int i = 0; i < gridNeta_; i++) {
                ed_arr[i] += Eb / fbNorm * fb_arr[i];
            }
        }
    }

    // output results
    std::ios_base::openmode modes;
    if (outputMode == 0) {
        if (eventId == 0) {
            modes = std::ios::out | std::ios::binary;
        } else {
            modes = std::ios::app | std::ios::binary;
        }
    } else {
        modes = std::ios::out;
    }

    std::ofstream outFile;
    std::stringstream fileNameDressed;
    fileNameDressed << filename << "_N_" << gridNeta_ << ".dat";
    outFile.open(fileNameDressed.str().c_str(), modes);
    if (outputMode == 0) {
        if (eventId == 0) {
            for (int i = 0; i < gridNeta_; i++) {
                outFile.write((char *)&(eta_arr[i]), sizeof(float));
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            outFile.write((char *)&(ed_arr[i]), sizeof(float));
        }
    } else {
        for (int i = 0; i < gridNeta_; i++) {
            outFile << std::scientific << std::setprecision(4) << eta_arr[i]
                    << "   " << ed_arr[i] << std::endl;
        }
    }
    outFile.close();
}

void MakeDensity::output_netBaryon_eta_distribution(
    std::string filename, const int eventId, const int outputMode) const {
    // compute the net baryon density profile
    std::vector<float> eta_arr(gridNeta_, 0.);
    std::vector<float> nB_arr(gridNeta_, 0.);
    for (int i = 0; i < gridNeta_; i++) {
        eta_arr[i] = -gridEtaSize_ / 2. + i * gridDeta_;
    }

    double two_sigma_eta_sq = 2. * sigma_eta_ * sigma_eta_;
    double sigmaDis = 5. * sigma_eta_;
    double norm_eta = 1. / (sqrt(2. * M_PI) * sigma_eta_);
    for (auto &string_i : QCD_string_output_arr_) {
        double nB_eta_l = string_i[19];
        double nB_eta_r = string_i[20];
        double nB_frac_l = string_i[23];
        double nB_frac_r = string_i[24];
        for (int i = 0; i < gridNeta_; i++) {
            double dis = std::abs(eta_arr[i] - nB_eta_l);
            if (dis < sigmaDis) {
                nB_arr[i] += nB_frac_l * exp(-dis * dis / two_sigma_eta_sq);
            }
            dis = std::abs(eta_arr[i] - nB_eta_r);
            if (dis < sigmaDis) {
                nB_arr[i] += nB_frac_r * exp(-dis * dis / two_sigma_eta_sq);
            }
        }
    }
    for (int i = 0; i < gridNeta_; i++) {
        nB_arr[i] *= norm_eta;
    }

    // output results
    std::ios_base::openmode modes;
    if (outputMode == 0) {
        if (eventId == 0) {
            modes = std::ios::out | std::ios::binary;
        } else {
            modes = std::ios::app | std::ios::binary;
        }
    } else {
        modes = std::ios::out;
    }

    std::ofstream outFile;
    std::stringstream fileNameDressed;
    fileNameDressed << filename << "_N_" << gridNeta_ << ".dat";
    outFile.open(fileNameDressed.str().c_str(), modes);
    if (outputMode == 0) {
        if (eventId == 0) {
            for (int i = 0; i < gridNeta_; i++) {
                outFile.write((char *)&(eta_arr[i]), sizeof(float));
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            outFile.write((char *)&(nB_arr[i]), sizeof(float));
        }
    } else {
        for (int i = 0; i < gridNeta_; i++) {
            outFile << std::scientific << std::setprecision(5) << eta_arr[i]
                    << "   " << nB_arr[i] << std::endl;
        }
    }
    outFile.close();
}

void MakeDensity::output_netElectricCharges_eta_distribution(
    std::string filename, const int eventId, const int outputMode) const {
    // compute the net electric charge density profile
    std::vector<float> eta_arr(gridNeta_, 0.);
    std::vector<float> nQ_arr(gridNeta_, 0.);
    for (int i = 0; i < gridNeta_; i++) {
        eta_arr[i] = -gridEtaSize_ / 2. + i * gridDeta_;
    }

    double two_sigma_eta_sq = 2. * sigma_eta_ * sigma_eta_;
    double sigmaDis = 5. * sigma_eta_;
    double norm_eta = 1. / (sqrt(2. * M_PI) * sigma_eta_);
    for (auto &string_i : QCD_string_output_arr_) {
        double nQ_eta_l, nQ_eta_r, nQ_frac_l, nQ_frac_r;
        nQ_eta_l = string_i[27];
        nQ_eta_r = string_i[28];
        nQ_frac_l = string_i[25];
        nQ_frac_r = string_i[26];
        for (int i = 0; i < gridNeta_; i++) {
            double dis = std::abs(eta_arr[i] - nQ_eta_l);
            if (dis < sigmaDis) {
                nQ_arr[i] += nQ_frac_l * exp(-dis * dis / two_sigma_eta_sq);
            }
            dis = std::abs(eta_arr[i] - nQ_eta_r);
            if (dis < sigmaDis) {
                nQ_arr[i] += nQ_frac_r * exp(-dis * dis / two_sigma_eta_sq);
            }
        }
    }
    for (int i = 0; i < gridNeta_; i++) {
        nQ_arr[i] *= norm_eta;
    }

    // output results
    std::ios_base::openmode modes;

    if (outputMode == 0) {
        if (eventId == 0) {
            modes = std::ios::out | std::ios::binary;
        } else {
            modes = std::ios::app | std::ios::binary;
        }
    } else {
        modes = std::ios::out;
    }

    std::ofstream outFile;
    std::stringstream fileNameDressed;
    fileNameDressed << filename << "_N_" << gridNeta_ << ".dat";
    outFile.open(fileNameDressed.str().c_str(), modes);

    if (outputMode == 0) {
        if (eventId == 0) {
            for (int i = 0; i < gridNeta_; i++) {
                outFile.write((char *)&(eta_arr[i]), sizeof(float));
            }
        }
        for (int i = 0; i < gridNeta_; i++) {
            outFile.write((char *)&(nQ_arr[i]), sizeof(float));
        }
    } else {
        for (int i = 0; i < gridNeta_; i++) {
            outFile << std::scientific << std::setprecision(5) << eta_arr[i]
                    << "   " << nQ_arr[i] << std::endl;
        }
    }
    outFile.close();
}

};  // namespace MCGlb
