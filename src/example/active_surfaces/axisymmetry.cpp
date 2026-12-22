/*
axisymmetry.cpp is part of CutFEM-Library.

CutFEM-Library is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

CutFEM-Library is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
CutFEM-Library. If not, see <https://www.gnu.org/licenses/>
*/


#include "../cutfem.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>


using mesh_t               = MeshQuad2;
using fun_test_t           = TestFunction<mesh_t>;
using fct_t                = FunFEM<mesh_t>;
using activemesh_t         = ActiveMesh<mesh_t>;
using interface_t          = AlgoimInterface<mesh_t, fct_t>;
using time_interface_t     = TimeInterface<mesh_t>;
using space_t              = GFESpace<mesh_t>;
using cutspace_t           = CutFESpace<mesh_t>;
using fem_t                = FEM<mesh_t>;
using algoimfem_t          = AlgoimCutFEMUnified<mesh_t, fct_t>;
using lagrange_t           = LagrangeQuad2;
using paraview_t           = Paraview<mesh_t>;
using Rd_t                 = mesh_t::Rd;


using namespace algoim_geometry;
using namespace globalVariable;



namespace example_4_1 {


    // Model parameters
    double D = 1.0;     // surface diffusion
    double k_on = 0.0;  // attachment rate
    double k_off = 0.0; // detachment rate
    double xi = 91;  // activity constant
    double eta_1 = 0.1; // exterior fluid viscosity
    double eta_2 = 10;  // interior fluid viscosity
    double gamma = 1.0; // passive surface tensions
    double eta_b = 0.0; // dilatational surface viscosity
    double eta_s0 = 1.0; // shear surface viscosity constant
    double R0 = 1.0;    // initial cell radius
    double initial_mode_amplitude = 0.0325;
    double T = 0.5;
    
    double r_s = 0.0;   // no numerical scission activated
    double f_s = 0.01;  // time between full redistancing

    // Discretization parameters
    const double X0 = -3.0;
    const double Y0 =  0.0;
    const double DX =  6.0;
    const double DY =  3.0;

    double h  = 0.04;
    double dT = 2e-3;
    const int nx = static_cast<int>(DX / h) + 1;
    const int ny = static_cast<int>(DY / h) + 1;


    const int frequency_paraview  = 45;
    const int checkpoint_interval = 300;
    const std::string restart_checkpoint = "";

    // Functions
    double phi0(double* P, int) {   // initial level set
        return std::sqrt(P[0]*P[0] + P[1]*P[1]) - R0 + Epsilon;   // Add Epsilon to avoid cutting through a node
    }

    double floor_y = 1e-8;
    double y_safe(const double y) {     // to avoid division with zero in the axisymmetric Stokes method
        return std::max(y, floor_y);
    }
    double safe_cos_theta(const double x, const double y) {
        const double distance = std::sqrt(x * x + y * y);
        if (distance < 1.0e-28)
            return 0.0;
        return std::clamp(x / distance, -1.0, 1.0);
    }

    double legendre_p3(double *P) {
        const double cost = safe_cos_theta(P[0], P[1]);
        return 0.5 * (5.0 * cost * cost * cost - 3.0 * cost);
    }

    double c_bulk_fun(double* P, int) {
        return 1.0;
    }

    double c_char_fun(double* P, int) { // characteristic concentration in the hill function law
        return 1.0;
    }

    double c_init_fun(double* P, int) {
        return 1.0 + initial_mode_amplitude*legendre_p3(P);
    }


    double xi_fun(double* P, int) {
        return xi0;
    }

    double eta_s_fun(double* P, int) {
        return eta_s0;
    }
}   // namespace example_4_1


// options for the cut quadrature routines
inline ProblemOption algoim_options(
    const int order_space_element_quadrature = -1) {
    ProblemOption option =
        algoim_geometry::algoim_options(order_space_element_quadrature);
    option.algoim_use_multipoly_ = true;
    option.algoim_bernstein_deg_ = 2;
    option.algoim_surface_quad_deg_ = 8;
    option.algoim_vol_quad_deg_ = 8;
    return option;
}


class DomainEvolution {

public:

    DomainEvolution(const mesh_t &Th, const QuadratureFormular1d &quadrature_time)
        : Lh(Th, DataFE<mesh_t>::P2),
            levelsets(quadrature_time.n),
            interface(quadrature_time),
            n(quadrature_time.n),
            q_time(quadrature_time)
    {}

    // initialize the interface in time quadrature points based on levelset functions
    void initialize(std::function<double(double *, int)> phi) {
        for (int itq = 0; itq < n; ++itq) {
            levelsets[itq].init(Lh, phi);     // interpolate phi onto the finite element space 
            interface.initAlgoim(itq, Lh.Th, levelsets[itq], algoim_options());  // construct the interface based on the levelset
        }
    }

    // evolve the levelset between quadrature points in the interval I_n = [t_{n-1}, t_n]
    void evolve(fct_t &vel, const double dT_slab) {

        // copy the last levelset from the previous time-slab into the first levelset of the current time slab
        std::copy(levelsets[n - 1].array().begin(), levelsets[n - 1].array().end(), levelsets[0].array().begin());
        
        for (int itq = 0; itq < n; ++itq) {

            // evolve the levelset on the interval I_{n,q}=[t_{q-1}^n, t_q^n] between two consecutive Gauss-Lobatto nodes
            if (itq < n - 1) {
                double dt_sub = dT_slab * (q_time[itq+1].x - q_time[itq].x);    // Delta t_{n,q} in the paper 
                LevelSet::move(levelsets[itq], vel, vel, dt_sub, levelsets[itq+1]);
            } 
            
            if (itq == n - 1) {
                if (r_s > 0 && !scission_applied) {
                    double r = compute_smallest_neck_radius(levelsets[itq]);
                    if (r <= r_s) {
                        perform_numerical_scission(levelsets[itq]);
                    }
                }

                if (f_s > 0 && (time_since_full_redist >= f_s)) {
                    // full redistancing
                    redistance(levelsets[itq], false);
                } else {
                    // all nodes except those belonging to cut elements are redistanced on all other time steps
                    redistance(levelsets[itq], true);
                }
            }

            interface_.initAlgoim(itq, Lh.Th, levelsets[itq], algoim_options());    // construct the interface from the updated levelsets

        }

    }

    // getters
    fct_t &levelset(const size_t i) {
        return levelsets.at(i);
    }
    const fct_t &levelset(const size_t i) const {
        return levelsets.at(i);
    }
    interface_t &interface(const size_t i) {
        return *static_cast<interface_t *>(interface[i]);
    }
    const interface_t &interface(const size_t i) const {
        return *static_cast<interface_t *>(interface[i]);
    }
    time_interface_t &time_interface() {
        return interface;
    }
    const time_interface_t &time_interface() const {
        return interface;
    }
    int n() const {
        return n;
    }
    
private:
    
    void redistance(fct_t &phi, const bool keep_cut_cells) {

    }

    double compute_smallest_neck_radius(fct_t &phi) {}

    void perform_numerical_scission(fct_t &phi) {

        scission_applied = true;

    }

    space_t Lh;
    std::vector<fct_t> levelsets;
    time_interface_t interface;
    const QuadratureFormular1d &q_time;     // Gauss-Lobatto quadrature scheme
    int n;  // number of Gauss-Lobatto quadrature points in the time interval
    
    bool scission_applied = false;
    double time_since_full_redist = std::numeric_limits<double>::infinity();
};

class Concentration {
    Concentration(const QuadratureFormular1d &quadrature_time) : q_time(quadrature_time) {}
};

class Hydrodynamics {

};




int main(int argc, char **argv) {
    MPIcf cfMPI(argc, argv);

    // Output goes below the example name, relative to the build directory.
    // A checkpoint restart must write into a new example directory.
    const std::string base_output_path = "../output_files/active_surfaces/" + example + "/";
    const std::string path_output_data = base_output_path + "data/";
    const std::string path_figures = base_output_path + "paraview/";
    
    if (MPIcf::IamMaster()) {
        std::filesystem::create_directories(path_output_data);
        std::filesystem::create_directories(path_figures);
    }
    std::ofstream output_data(path_output_data + "output.dat", std::ofstream::out);

    // Discretize space and time
    mesh Th(nx, ny, X0, Y0, DX, DY);
    int num_time_steps = static_cast<int>(T / dT);
    dT = T / num_time_steps;

    constexpr size_t quadrature_order_time = 3;
    const QuadratureFormular1d &q_time(*Lobatto(quadrature_order_time));
    const int last_quad_pt_time = q_time.n - 1;

    Mesh1 TimeDiscretization(num_time_steps + 1, 0.0, T);

    // Finite element spaces
    FESpace1 Ih(TimeDiscretization, DataFE<Mesh1>::P1Poly);
    lagrange_t FEvelocity(2);
    space_t VelV(Th, FEvelocity);           // Velocity space
    space_t Q(Th, DataFE<mesh_t>::P1);      // Pressure space
    space_t V(Th, DataFE<mesh_t>::P2);      // Concentration space
    space_t V_int(Th, DataFE<mesh_t>::P3);  // for interpolation

    // Finite element functions
    fct_t vel(VelV, 0.0);
    fct_t ch(V, c_init);
    
    // Analytical functions
    auto xi = analytic(xi_fun);
    auto c_bulk = analytic(c_bulk_fun);
    auto y = analytic(fun_y);
    auto y_safe = analytic(fun_y_safe);

    DomainEvolution domain(Th, q_time);
    domain.initialize(phi0);

    Concentration concentration(q_time);

    // todo: fix the algoim integration routines to compute initial volume, area and mass


    double reaction_integral_total = 0.0;

    if (MPIcf::IamMaster()) {
        output_data << std::unitbuf;

        // todo: write initial output
    }

    for (int iter = 0; iter < num_time_steps; ++iter) {



    }


    return 0;
}