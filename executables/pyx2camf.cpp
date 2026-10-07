#include "dhf_sph.h"
#include "dhf_sph_ca.h"
#include "general.h"
#include "int_sph.h"
#include <Eigen/Core>
#include <Eigen/LU>
#include <bitset>
#include <vector>
#include <limits>
#include <iostream>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

using namespace Eigen;
using namespace std;

namespace py = pybind11;

// SOC integrals within X2CAMF scheme
vector<MatrixXd> amfi(const int input_string, const int atom_number,
                      const int nshell, const int nbas, const int printLevel,
                      const Eigen::MatrixXi &shell,
                      const Eigen::MatrixXd &exp_a,
                      const double speed_of_light = SPEED_OF_LIGHT_DEFAULT)
{
    speedOfLight = speed_of_light;
    // input_string is a internally coded string
    auto input_config = std::bitset<8>(input_string);
    bool Gaunt = input_config[0];
    bool gauge = input_config[1];
    bool gauNuc = input_config[2];
    bool aoc = input_config[3];
    bool pt = input_config[4];
    bool pcc = input_config[5];
    bool int4c = input_config[6];
    bool sdGaunt = input_config[7];
    bool allint = true, renormS = false, spinFree, twoC; // internal parameters, don't change.
    if(pt)
    {
        spinFree = true; twoC = true;
        if(pcc)
        {
            cout << "ERROR: PCC is not implemented for PT scheme." << endl;
            exit(99);
        }
    }
    else
    {
        spinFree = false; twoC = false;
    }
    Eigen::VectorXi shell_vec(nbas);
    Eigen::VectorXd exp_a_vec(nbas);
    for (int i = 0; i < nbas; i++){
        shell_vec(i) = shell(i,0);
        exp_a_vec(i) = exp_a(i,0);
        if(printLevel >= 4) cout << shell(i,0) << " " << exp_a(i,0) << endl;
    }
    INT_SPH intor(atom_number, nshell, nbas, shell, exp_a);
    DHF_SPH *scfer;
    if (aoc)
    {
        scfer = new DHF_SPH_CA(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                               gauNuc);
    }
    else
    {
        scfer = new DHF_SPH(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                            gauNuc);
    }
    scfer->convControl = 1e-9;
    scfer->runSCF(twoC, renormS);
    vMatrixXd amfi;
    if(!pcc) amfi = scfer->get_amfi_unc(intor, twoC, "partialFock", Gaunt, gauge, int4c, sdGaunt);
    else amfi = scfer->x2c2ePCC(int4c);
    MatrixXd amfi_all;
    if(int4c) amfi_all = Rotate::unite_irrep_4c(amfi, intor.irrep_list);
    else amfi_all = Rotate::unite_irrep(amfi, intor.irrep_list);

    vector<MatrixXd> results;
    results.push_back(amfi_all);

    if(printLevel >= 4)
    {
        cout << "libx2camf.amfi finished normally." << endl;
    }

    delete scfer;
    return results;
}

vector<MatrixXd> atm_integrals(const int input_string, const int atom_number,
                               const int nshell, const int nbas, const int printLevel,
                               const Eigen::MatrixXi &shell,
                               const Eigen::MatrixXd &exp_a,
                               const double speed_of_light = SPEED_OF_LIGHT_DEFAULT,
                               const bool spin_free = false)
{
    speedOfLight = speed_of_light;
    // input_string is a internally coded string
    auto input_config = std::bitset<8>(input_string);
    bool Gaunt = input_config[0];
    bool gauge = input_config[1];
    bool gauNuc = input_config[2];
    bool aoc = input_config[3];
    bool sdGaunt = input_config[4];
    bool allint = true, renormS = false, twoC = false;
    bool spinFree = spin_free; // 4c SF-DHF when true; 4c DC otherwise
    Eigen::VectorXi shell_vec(nbas);
    Eigen::VectorXd exp_a_vec(nbas);
    for (int i = 0; i < nbas; i++){
        shell_vec(i) = shell(i,0);
        exp_a_vec(i) = exp_a(i,0);
        if(printLevel >= 4) cout << shell(i,0) << " " << exp_a(i,0) << endl;
    }
    INT_SPH intor(atom_number, nshell, nbas, shell, exp_a);
    DHF_SPH *scfer;
    if (aoc)
    {
        scfer = new DHF_SPH_CA(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                               gauNuc);
    }
    else
    {
        scfer = new DHF_SPH(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                            gauNuc);
    }
    scfer->convControl = 1e-9;
    scfer->runSCF(twoC, renormS);
    
    auto so_2c = Rotate::unite_irrep(scfer->get_amfi_unc(intor, twoC, "partialFock", Gaunt, gauge, false, sdGaunt), intor.irrep_list);
    // The den_fw should be called after so_2c, since the X and R matrices are not available before that.
    vMatrixXd den_fw = scfer->get_density_fw();
    auto fock_2c = Rotate::unite_irrep(scfer->get_fock_fw(), intor.irrep_list);
    auto den_2c = Rotate::unite_irrep(den_fw, intor.irrep_list);
    //
    auto fock_2c_2e = Rotate::unite_irrep(scfer->get_fock_4c_2ePart(den_fw, true), intor.irrep_list);
    auto fock_2c_K = Rotate::unite_irrep(scfer->get_fock_4c_K(den_fw, true), intor.irrep_list);

    auto atm_X = Rotate::unite_irrep(scfer->get_X(), intor.irrep_list);
    auto atm_R = Rotate::unite_irrep(scfer->get_R(), intor.irrep_list);

    auto so_4c = Rotate::unite_irrep_4c(scfer->get_amfi_unc(intor, twoC, "partialFock", Gaunt, gauge, true, sdGaunt), intor.irrep_list);
    auto fock_4c = Rotate::unite_irrep_4c(scfer->get_fock_4c(), intor.irrep_list);
    auto den_4c = Rotate::unite_irrep_4c(scfer->get_density(), intor.irrep_list);
    auto h1e_4c = Rotate::unite_irrep_4c(scfer->get_h1e_4c(), intor.irrep_list);
    auto fock_4c_2e = Rotate::unite_irrep_4c(scfer->get_fock_4c_2ePart(scfer->get_density(), false), intor.irrep_list);
    auto fock_4c_K = Rotate::unite_irrep_4c(scfer->get_fock_4c_K(scfer->get_density(), false), intor.irrep_list);

    delete scfer;
    
    /*
        fock_4c: 4c Fock matrix (h1e_4c + fock_4c_2e)
        h1e_4c: 4c one-electron Hamiltonian
        fock_4c_2e: 4c effective two-electron Veff
        fock_4c_K: 4c exchange part of Coulomb and the entire Breit term
        so_4c: Spin-dependent Coulomb and the entire Breit term
        den_4c: 4c density matrix

        so_2c is the FW transformed so_4c
        fock_2c is the FW transformed fock_4c
        den_2c is the "FW transformed" den_4c (NOT the 2c density matrix from the SCF procedure)
        fock_2c_2e: 2c Veff obtained using den_2c (NOT the FW transformed fock_4c_2e)
        fock_2c_K: 2c exchange obtained using den_2c (NOT the FW transformed fock_4c_K)

        atm_X: X matrix from atomic fock_4c
        atm_R: R matrix from atm_X
    */
    
    vector<MatrixXd> results{atm_X, atm_R, h1e_4c, fock_4c, fock_2c, fock_4c_2e, fock_2c_2e, fock_4c_K, fock_2c_K, so_4c, so_2c, den_4c, den_2c};

    if(printLevel >= 4)
    {
        cout << "libx2camf.atm_integrals finished normally." << endl;
    }

    return results;
}

vector<MatrixXd> pcc_K(const int input_string, const int atom_number,
                       const int nshell, const int nbas, const int printLevel,
                       const Eigen::MatrixXi &shell,
                       const Eigen::MatrixXd &exp_a,
                       const double speed_of_light = SPEED_OF_LIGHT_DEFAULT)
{
    speedOfLight = speed_of_light;
    // input_string is a internally coded string
    auto input_config = std::bitset<8>(input_string);
    bool Gaunt = input_config[0];
    bool gauge = input_config[1];
    bool gauNuc = input_config[2];
    bool aoc = input_config[3];
    bool pt = input_config[4];
    bool pcc = input_config[5];
    bool int4c = input_config[6];
    bool sdGaunt = input_config[7];
    bool allint = true, renormS = false, spinFree, twoC; // internal parameters, don't change.
    if(pt)
    {
        spinFree = true; twoC = true;
        if(pcc)
        {
            cout << "ERROR: PCC is not implemented for PT scheme." << endl;
            exit(99);
        }
    }
    else
    {
        spinFree = false; twoC = false;
    }
    Eigen::VectorXi shell_vec(nbas);
    Eigen::VectorXd exp_a_vec(nbas);
    for (int i = 0; i < nbas; i++){
        shell_vec(i) = shell(i,0);
        exp_a_vec(i) = exp_a(i,0);
        if(printLevel >= 4) cout << shell(i,0) << " " << exp_a(i,0) << endl;
    }
    INT_SPH intor(atom_number, nshell, nbas, shell, exp_a);
    DHF_SPH *scfer;
    if (aoc)
    {
        scfer = new DHF_SPH_CA(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                               gauNuc);
    }
    else
    {
        scfer = new DHF_SPH(intor, "input", printLevel, spinFree, twoC, Gaunt, gauge, allint,
                            gauNuc);
    }
    scfer->convControl = 1e-9;
    scfer->runSCF(twoC, renormS);
    vMatrixXd amfi = scfer->x2c2ePCC_K(int4c);
    MatrixXd amfi_all;
    if(int4c) amfi_all = Rotate::unite_irrep_4c(amfi, intor.irrep_list);
    else amfi_all = Rotate::unite_irrep(amfi, intor.irrep_list);

    vector<MatrixXd> results;
    results.push_back(amfi_all);

    if(printLevel >= 4)
    {
        cout << "libx2camf.pcc_k finished normally." << endl;
    }

    delete scfer;
    return results;
}


// Atomic SCF driver for basis-set work: returns the SCF energy and, for each kappa block,
// the spinor energies, coefficients and occupations (electronic solutions only).
//   scf_type 0: 4c DHF (Dirac-Coulomb, optionally Gaunt/gauge; spin-free if spin_free)
//            1: X2C-1e HF (spin-free if spin_free)
//            2: X2C-1e HF with the X2CAMF spin-orbit integrals of a preceding 4c DHF added
//               to the one-electron Hamiltonian (the recipe of the "-SO" contracted sets)
//   occ_file: file searched for "%occAMFI_<ATOM>"; default occupations when not found.
//   nuc_model: 0 = point or (gau_nuc) the built-in Gaussian nucleus; 1 Fermi (c, a),
//              2 Gaussian (exponent), 3 uniform sphere (radius), by radial quadrature (bohr).
py::dict atom_scf(const int atom_number, const int nshell, const int nbas, const int printLevel,
                  const Eigen::MatrixXi &shell, const Eigen::MatrixXd &exp_a,
                  const double speed_of_light = SPEED_OF_LIGHT_DEFAULT,
                  const int scf_type = 0, const bool spin_free = false,
                  const bool gaunt = false, const bool gauge = false,
                  const bool gau_nuc = false, const bool aoc = false,
                  const std::string occ_file = "input", const double conv = 1e-9,
                  const int max_iter = 100, const int nuc_model = 0,
                  const double nuc_p1 = 0.0, const double nuc_p2 = 0.0)
{
    speedOfLight = speed_of_light;
    const bool twoC = (scf_type != 0);
    const bool allint = true, renormS = false;
    INT_SPH intor(atom_number, nshell, nbas, shell, exp_a);
    if (nuc_model != 0)
    {
        if (gau_nuc) throw std::invalid_argument("atom_scf: nuc_model and gau_nuc are exclusive");
        intor.set_nuclear_model(nuc_model, nuc_p1, nuc_p2);
    }
    auto make = [&](bool sf, bool two_c, bool g1, bool g2) -> DHF_SPH* {
        if (aoc) return new DHF_SPH_CA(intor, occ_file, printLevel, sf, two_c, g1, g2, allint, gau_nuc);
        return new DHF_SPH(intor, occ_file, printLevel, sf, two_c, g1, g2, allint, gau_nuc);
    };
    DHF_SPH *scfer;
    if (scf_type == 0) scfer = make(spin_free, false, gaunt, gauge);
    else if (scf_type == 1) scfer = make(spin_free, true, false, false);
    else if (scf_type == 2)
    {
        scfer = make(false, true, false, false);
        DHF_SPH *scfer2 = new DHF_SPH(intor, occ_file, printLevel, false, false, gaunt, gauge, allint, gau_nuc);
        scfer2->convControl = conv;
        scfer2->maxIter = max_iter;
        scfer2->runSCF(false, renormS);
        vMatrixXd h1e = scfer->get_h1e_4c();
        vMatrixXd amfso = scfer2->get_amfi_unc(intor, false, "partialFock", gaunt, gauge);
        for (int ir = 0; ir < h1e.rows(); ir++) h1e(ir) += amfso(ir);
        scfer->set_h1e_4c(h1e);
        delete scfer2;
    }
    else throw std::invalid_argument("atom_scf: scf_type must be 0, 1 or 2");
    scfer->convControl = conv;
    scfer->maxIter = max_iter;
    scfer->runSCF(twoC, renormS);

    py::dict res;
    py::list blocks;
    vMatrixXd ovlp = scfer->get_overlap_4c();
    vMatrixXd fock = scfer->get_fock_4c();
    vMatrixXd h1e = scfer->get_h1e_4c();
    vMatrixXd den = scfer->get_density();
    vVectorXd occ = scfer->get_occNumber();
    for (int ir = 0; ir < scfer->irrep_list.rows(); ir += scfer->irrep_list(ir).two_j + 1)
    {
        const int n = scfer->irrep_list(ir).size;
        py::dict b;
        b["l"] = scfer->irrep_list(ir).l;
        b["two_j"] = scfer->irrep_list(ir).two_j;
        b["exp"] = intor.shell_list(scfer->irrep_list(ir).l).exp_a;
        if (twoC)
        {
            b["e"] = VectorXd(scfer->ene_orb(ir));
            b["c"] = MatrixXd(scfer->coeff(ir));
        }
        else
        {
            b["e"] = VectorXd(scfer->ene_orb(ir).tail(n));
            b["c"] = MatrixXd(scfer->coeff(ir).rightCols(n));
        }
        b["occ"] = VectorXd(occ(ir));
        b["ovlp"] = ovlp(ir);
        b["fock"] = fock(ir);
        b["h1e"] = h1e(ir);
        b["den"] = den(ir);
        blocks.append(b);
    }
    res["blocks"] = blocks;
    // ene_scf is only evaluated by runSCF on convergence
    res["e_scf"] = scfer->is_converged() ? scfer->ene_scf : std::numeric_limits<double>::quiet_NaN();
    res["converged"] = scfer->is_converged();
    delete scfer;
    return res;
}


PYBIND11_MODULE(libx2camf, m)
{
    m.doc() = "Python Interface to X2CAMF code."; // optional module docstring
    m.def("amfi", &amfi, "Compute the AMFI matrix",
          py::arg("input_string"), py::arg("atom_number"),
          py::arg("nshell"), py::arg("nbas"), py::arg("printLevel"),
          py::arg("shell"), py::arg("exp_a"),
          py::arg("speed_of_light") = SPEED_OF_LIGHT_DEFAULT);
    m.def("atm_integrals", &atm_integrals, "Compute all the atomic integrals",
          py::arg("input_string"), py::arg("atom_number"),
          py::arg("nshell"), py::arg("nbas"), py::arg("printLevel"),
          py::arg("shell"), py::arg("exp_a"),
          py::arg("speed_of_light") = SPEED_OF_LIGHT_DEFAULT,
          py::arg("spin_free") = false);
    m.def("pcc_K", &pcc_K, "Compute the exchange-only 2e-PCC matrix",
          py::arg("input_string"), py::arg("atom_number"),
          py::arg("nshell"), py::arg("nbas"), py::arg("printLevel"),
          py::arg("shell"), py::arg("exp_a"),
          py::arg("speed_of_light") = SPEED_OF_LIGHT_DEFAULT);
    m.def("atom_scf", &atom_scf, "Atomic SCF: energy, spinor energies and coefficients per kappa",
          py::arg("atom_number"), py::arg("nshell"), py::arg("nbas"), py::arg("printLevel"),
          py::arg("shell"), py::arg("exp_a"),
          py::arg("speed_of_light") = SPEED_OF_LIGHT_DEFAULT,
          py::arg("scf_type") = 0, py::arg("spin_free") = false,
          py::arg("gaunt") = false, py::arg("gauge") = false,
          py::arg("gau_nuc") = false, py::arg("aoc") = false,
          py::arg("occ_file") = "input", py::arg("conv") = 1e-9,
          py::arg("max_iter") = 100, py::arg("nuc_model") = 0,
          py::arg("nuc_p1") = 0.0, py::arg("nuc_p2") = 0.0);
}
