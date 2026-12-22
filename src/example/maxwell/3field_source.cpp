// Dependencies
#include <cmath>
#include <cassert>
#include <algorithm>
#include <array>
#include <filesystem>
#include <iomanip>
#include <span>
#include <string>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <vector>
#if defined(CUTFEM_HAS_GMSH)
#include <gmsh.h>
#endif
#include "cutfem.hpp"


using namespace globalVariable; // to access some globally defined constants


namespace Sphere {

    double k   = 1.;
    double eps = 1.;
    double mu  = 1.;

    double tau_w = 1e0;
    double tau_a = 1e0;
    double tau_m = 1e0;
    double tau_b = 1e0;

    double lambda_u  = 10;
    double lambda_xi = 10;
    
    R3 shift(0.5, 0.5, 0.5);
    constexpr double radius = 0.35;

    double phi(double *P, int i) {
        
        return -((P[0] - shift.x) * (P[0] - shift.x) + (P[1] - shift.y) * (P[1] - shift.y) +
           (P[2] - shift.z) * (P[2] - shift.z) - radius * radius + Epsilon);
    }

    double levelset_radius() {
        const double radius2 = radius * radius - Epsilon;
        if (radius2 <= 0.)
            throw std::runtime_error("Sphere level-set radius is not positive.");
        return std::sqrt(radius2);
    }

    void generate_fitted_sphere_gmsh(int argc, char **argv, const double h, const std::string &filename) {
#if defined(CUTFEM_HAS_GMSH)
        std::filesystem::create_directories(std::filesystem::path(filename).parent_path());

        gmsh::initialize(argc, argv);
        gmsh::option::setNumber("General.Terminal", 0);
        gmsh::model::add("maxwell_fitted_sphere");

        try {
            const int volume_tag = gmsh::model::occ::addSphere(shift.x, shift.y, shift.z, levelset_radius());
            gmsh::model::occ::synchronize();

            std::vector<std::pair<int, int>> boundary_entities;
            gmsh::model::getBoundary({{3, volume_tag}}, boundary_entities, false, false);

            std::vector<int> surface_tags;
            for (const auto &[dim, tag] : boundary_entities) {
                if (dim == 2)
                    surface_tags.push_back(tag);
            }

            if (!surface_tags.empty())
                gmsh::model::addPhysicalGroup(2, surface_tags, 1);
            gmsh::model::addPhysicalGroup(3, {volume_tag}, 3);

            gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
            gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 0);
            gmsh::option::setNumber("Mesh.MeshSizeFromCurvature", 0);
            gmsh::option::setNumber("Mesh.MeshSizeMin", h);
            gmsh::option::setNumber("Mesh.MeshSizeMax", h);

            gmsh::model::mesh::generate(3);
            gmsh::write(filename);
        } catch (...) {
            gmsh::finalize();
            throw;
        }

        gmsh::finalize();
#else
        (void)argc;
        (void)argv;
        (void)h;
        (void)filename;
        throw std::runtime_error(
            "Fitted sphere generation needs the Gmsh C++ SDK; configure CMake with GMSH_ROOT."
        );
#endif
    }

    double fitted_sphere_mesh_size(const int refinement) {
        return 0.20 / std::pow(2., refinement);
    }

    double normal(double *P, int i) {
        if (i == 0)
            return (P[0] - shift.x) / std::sqrt((P[0] - shift.x) * (P[0] - shift.x) + (P[1] - shift.y) * (P[1] - shift.y) + (P[2] - shift.z) * (P[2] - shift.z));
        else if (i == 1)
            return (P[1] - shift.y) / std::sqrt((P[0] - shift.x) * (P[0] - shift.x) + (P[1] - shift.y) * (P[1] - shift.y) + (P[2] - shift.z) * (P[2] - shift.z));
        else
            return (P[2] - shift.z) / std::sqrt((P[0] - shift.x) * (P[0] - shift.x) + (P[1] - shift.y) * (P[1] - shift.y) + (P[2] - shift.z) * (P[2] - shift.z));
    }

    double omegaexact(double *P, int i, int dom) {
        // This is Im(omega)
        double x = P[0], y = P[1], z = P[2];
        
        if (i == 0)
            return sin(pi*y)*sin(pi*z);
        else if (i == 1)
            return sin(pi*x)*sin(pi*z);
        else    
            return sin(pi*x)*sin(pi*y);
    }

    double uexact(double *P, int i, int dom) { 
        // u = i/k*curl(omega)
        double x = P[0], y = P[1], z = P[2];
        
        if (i == 0)
            return  -(pi*sin(pi*x)*(cos(pi*y) - cos(pi*z)))/k;
        else if (i == 1)
            return (pi*sin(pi*y)*(cos(pi*x) - cos(pi*z)))/k;
        else
            return -(pi*sin(pi*z)*(cos(pi*x) - cos(pi*y)))/k;
    }

    double xiexact(double *P, int i, int dom) {
        // xi = 1/(mu*eps)*curl(u)
        double x = P[0], y = P[1], z = P[2];

        if (i == 0)
            return -(2*pi*pi*sin(pi*y)*sin(pi*z))/(eps*k*mu);
        else if (i == 1)
            return -(2*pi*pi*sin(pi*x)*sin(pi*z))/(eps*k*mu);
        else 
            return -(2*pi*pi*sin(pi*x)*sin(pi*y))/(eps*k*mu);
    }


    double jexact(double *P, int i, int dom) {
        // j = curl(mu^{-1} u) - i*k*epsi*omega 
        double x = P[0], y = P[1], z = P[2];

        if (i == 0)
            return -(sin(pi*y)*sin(pi*z)*(- eps*mu*k*k + 2*pi*pi))/(k*mu);
        else if (i == 1)
            return -(sin(pi*x)*sin(pi*z)*(- eps*mu*k*k + 2*pi*pi))/(k*mu);
        else
            return -(sin(pi*x)*sin(pi*y)*(- eps*mu*k*k + 2*pi*pi))/(k*mu);
        

    }
    double curlj(double *P, int i, int dom) {

        double x = P[0], y = P[1], z = P[2];

        if (i == 0)
            return -(pi*sin(pi*x)*(- eps*mu*k*k + 2*pi*pi)*(cos(pi*y) - cos(pi*z)))/(k*mu);
        else if (i == 1)
            return (pi*sin(pi*y)*(- eps*mu*k*k + 2*pi*pi)*(cos(pi*x) - cos(pi*z)))/(k*mu);
        else
            return -(pi*sin(pi*z)*(- eps*mu*k*k + 2*pi*pi)*(cos(pi*x) - cos(pi*y)))/(k*mu);
    }

    double fp(double *P, int i, int dom) {
        // fp = grad(p)

        double x = P[0], y = P[1], z = P[2];

        if (i == 0)
            return 2.*(x - shift.x);
        else if (i == 1)
            return 2.*(y - shift.y);
        else
            return 2.*(z - shift.z);
    }

    double pexact(double *P, int i, int dom) {
        return -phi(P, i);
    }

    double uexact_fitted(double *P, int i) {
        return uexact(P, i, 0);
    }

    double omegaexact_fitted(double *P, int i) {
        return omegaexact(P, i, 0);
    }

    double xiexact_fitted(double *P, int i) {
        return xiexact(P, i, 0);
    }

    double pexact_fitted(double *P, int i) {
        return pexact(P, i, 0);
    }

    double div_e(double *P, int i, int dom) {return 0.;}

    double zero_function(double *P, int i) {return 0.;}

}   // namespace Sphere

using mesh_t        = Mesh3;
using fun_test_t    = TestFunction<mesh_t>;
using fct_t         = FunFEM<mesh_t>;
using activemesh_t  = ActiveMesh<mesh_t>;
using interface_t   = InterfaceLevelSet<mesh_t>;
using fespace_t     = GFESpace<mesh_t>;
using cut_fespace_t = CutFESpace<mesh_t>;
using cutfem_t      = CutFEM<mesh_t>;
using fem_t         = FEM<mesh_t>;

// Define method and stabilization, and polynomial order in time and space
using namespace Sphere;


#define unfitted
//#define fitted

int main(int argc, char **argv) {

    std::string method, stabilization;


#if defined(fitted)
    method = "fitted";
#elif defined(unfitted)
    method = "unfitted";
#else
#error "No method defined"
#endif

    MPIcf cfMPI(argc, argv);

    const size_t iterations = 3;   // number of mesh refinements
    size_t nx = 6;
    size_t ny = 6;
    size_t nz = 6;
    std::array<double, iterations> xi_L2{}, u_L2{}, omega_L2{}, p_L2{}, div_uh_max{}, div_uh_L2{}, hs{}, conv_xi{}, conv_u{}, conv_omega{}, conv_p{};

    const std::string solver_name("umfpack");
    constexpr int rt0_boundary_flux_quadrature_order = 9;

    std::string path_output_data("../output_files/maxwell/sphere_source/data/");
    std::string path_output_figures("../output_files/maxwell/sphere_source/paraview/");    

    if (MPIcf::IamMaster()) {
        std::filesystem::create_directories(path_output_data);
        std::filesystem::create_directories(path_output_figures);
    }

    // Iterate over mesh sizes
    for (int j = 0; j < iterations; ++j) {
        if (MPIcf::IamMaster() && (iterations > 1)) {
            std::cout << "--------------------------------------------" << '\n';
            std::cout << "Iteration " << j + 1 << "/" << iterations << '\n';
        }

    #ifdef unfitted
        const double x0 = 0., y0 = 0., z0 = 0.;
        const double lx = 1., ly = 1., lz = 1.;
        const mesh_t Th(nx, ny, nz, x0, y0, z0, lx, ly, lz);
        const double h = lx / (nx - 1);
    #else
        const std::string mesh_filename = "../meshes/sphere_" + std::to_string(j) + ".mesh";
        if (MPIcf::IamMaster() && !std::filesystem::exists(mesh_filename)) {
            generate_fitted_sphere_gmsh(argc, argv, fitted_sphere_mesh_size(j), mesh_filename);
        }
        MPIcf::Barrier();
        const mesh_t Th(mesh_filename, MeshFormat::mesh_gmsh);  
        // const double h = Th.get_largest_mesh_size();
        const double h = fitted_sphere_mesh_size(j);
    #endif

        if (MPIcf::IamMaster())
            std::cout << "h = " << h << "\n";
        
        hs.at(j)  = h;

        
        fespace_t R(Th, DataFE<mesh_t>::RT0_scaled_face);
        fespace_t N(Th, DataFE<mesh_t>::Ned0_scaled_edge);
        // fespace_t N(Th, DataFE<mesh_t>::Ned0);
        // fespace_t R(Th, DataFE<mesh_t>::RT0);
        fespace_t P(Th, DataFE<mesh_t>::P0);
        fespace_t L(Th, DataFE<mesh_t>::P1);

        Lagrange3 lagrange_space(2);
        fespace_t V(Th, lagrange_space);
        
        Normal n;

    #if defined(unfitted)
        fct_t levelset(L, phi);
        interface_t interface(Th, levelset);
        
        activemesh_t Thi(Th);
        Thi.truncate(interface, -1);

        cut_fespace_t Vh(Thi, V);
        cut_fespace_t Nh(Thi, N);
        cut_fespace_t Rh(Thi, R);
        cut_fespace_t Ph(Thi, P);
        cut_fespace_t Lh(Thi, L);

        cutfem_t maxwell(Nh);
        maxwell.add(Rh);
        maxwell.add(Ph);

        const size_t nb_dofs_xi    = Nh.get_nb_dof();
        const size_t nb_dofs_u     = Rh.get_nb_dof();
        const size_t nb_dofs_p     = Ph.get_nb_dof();

    
        fct_t curlj_func(Vh, curlj);
        fct_t fp_func(Vh, fp);
        fct_t u_exact(Rh, uexact);
        fct_t xi_exact(Nh, xiexact);
        fct_t omega_exact(Nh, omegaexact);
        fct_t p_exact(Lh, pexact);
        // fct_t normal_phi(Vh, normal);

        fun_test_t xi(Nh, 3, 0), tau(Nh, 3, 0);
        fun_test_t u(Rh, 3, 0), v(Rh, 3, 0);
        fun_test_t p(Ph, 1, 0), q(Ph, 1, 0);

    #else        
        fem_t maxwell(N);
        maxwell.add(R);
        maxwell.add(P);

        const size_t nb_dofs_xi = N.get_nb_dof();
        const size_t nb_dofs_u  = R.get_nb_dof();
        const size_t nb_dofs_p  = P.get_nb_dof();

        fct_t curlj_func(V, curlj);
        fct_t fp_func(V, fp);
        fct_t u_exact(V, uexact);
        fct_t xi_exact(N, xiexact);
        fct_t omega_exact(N, omegaexact);
        fct_t p_exact(L, pexact);
        fct_t xi_boundary(N, xiexact);

        fun_test_t xi(N, 3, 0), tau(N, 3, 0);
        fun_test_t u(R, 3, 0), v(R, 3, 0);
        fun_test_t p(P, 1, 0), q(P, 1, 0);
    #endif


        // Equation 1. This is the negative of the corresponding row in the
        // anti-symmetric source formulation, making the mixed blocks symmetric.
        maxwell.addBilinear(
            - innerProduct(mu*eps*xi, tau)
            + innerProduct(u, curl(tau))
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        // Nitsche terms for enforcing n x xi on Gamma
        #if defined(unfitted)
        maxwell.addBilinear(
            - innerProduct(u, cross(n, tau))
            - innerProduct(cross(n, xi), v)
            - innerProduct(lambda_xi/h * cross(n, xi), cross(n, tau))
            , interface
        );
        maxwell.addLinear(
            - innerProduct(cross(n, xi_exact), v)
            - innerProduct(cross(n, xi_exact), lambda_xi/h * cross(n, tau))
            , interface
        );
        #endif


        // Equation 2
        maxwell.addBilinear(
            + innerProduct(curl(xi), v)
            - innerProduct(k*k*u, v)
            - innerProduct(p, div(v))
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        #if defined(unfitted)
        maxwell.addBilinear(
            // + innerProduct(u*n, q)  // remove, since this destroys the divergence constraint
            + innerProduct(lambda_u/h * u*n, v*n)
            , interface
        );
        #endif

        maxwell.addLinear(
            + innerProduct(curlj_func.exprList(), 1./eps * v)
            + innerProduct(fp_func.exprList(), v)
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        #if defined(unfitted)
        maxwell.addLinear(
            // + innerProduct(u_exact*n, q)  // remove, since this destroys the divergence constraint
            + innerProduct(u_exact*n, lambda_u/h * v*n)
            , interface
        );
        #endif

        // Equation 3
        maxwell.addBilinear(
            - innerProduct(div(u), q)
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        
        #if defined(unfitted)
        maxwell.addPatchStabilization(
            - innerProduct(tau_w * jump(xi), jump(tau))
            - innerProduct(tau_a * jump(u), jump(v))
            + innerProduct(tau_m * jump(curl(xi)), jump(v))
            + innerProduct(tau_m * jump(u), jump(curl(tau)))
            - innerProduct(tau_b * jump(p), jump(div(v)))
            - innerProduct(tau_b * jump(div(u)), jump(q))
            , Thi
        );

        #endif

        #if !defined(unfitted)
        const double mean_p = integral(Th, p_exact, 0);
        maxwell.addLagrangeMultiplier(
            + innerProduct(1., q)
            , mean_p
            , Th
        );

        BoundaryDirichlet<mesh_t> bc_xi(N);
        BoundaryDirichlet<mesh_t> bc_u(R);

        bc_xi.apply_inhomogeneous(maxwell.mat_, 0);
        bc_u.apply_inhomogeneous(maxwell.mat_, nb_dofs_xi);

        bc_xi.apply(maxwell.rhs_, xi_boundary, 0);
        bc_u.apply_rt0_flux_moments(
            maxwell.rhs_,
            uexact,
            nb_dofs_xi,
            rt0_boundary_flux_quadrature_order
        );

        bc_xi.finalize_inhomogeneous(maxwell.mat_, maxwell.rhs_, 0);
        bc_u.finalize_inhomogeneous(maxwell.mat_, maxwell.rhs_, nb_dofs_xi);
        #endif

        if (MPIcf::IamMaster())
            matlab::Export(maxwell.mat_, path_output_data + "matrix_3field_dirichlet_" + method + "_" + std::to_string(j) + ".dat");

        maxwell.solve(solver_name);

        std::span<double> data_xi = std::span<double>(maxwell.rhs_.data(), nb_dofs_xi);
        std::span<double> data_u     = std::span<double>(maxwell.rhs_.data() + nb_dofs_xi, nb_dofs_u);
        std::span<double> data_p     = std::span<double>(maxwell.rhs_.data() + nb_dofs_xi + nb_dofs_u, nb_dofs_p);

    #if defined(unfitted)
        fct_t xi_h(Nh, data_xi);
        fct_t u_h(Rh, data_u);
        fct_t p_h(Ph, data_p);
        fct_t omega_h(Nh);
        std::copy(data_xi.begin(), data_xi.end(), omega_h.v.begin());
        fct_t j_exact(Nh, jexact);

        for (size_t i = 0; i < omega_h.v.size(); ++i) {
            omega_h.v[i] = -omega_h.v[i]/k + j_exact.v[i]/(k*eps);
        }
        
        auto duhxdx = dx(u_h.expr(0));
        auto duhydy = dy(u_h.expr(1));
        auto duhzdz = dz(u_h.expr(2));
        auto div_uh = duhxdx + duhydy + duhzdz;

        double err_xi   = L2normCut(xi_h, xiexact, 0, 3);
        double err_u       = L2normCut(u_h, uexact, 0, 3);
        double err_omega   = L2normCut(omega_h, omegaexact, 0, 3);
        double err_p       = L2normCut(p_h, pexact, 0, 1);
        double err_div     = L2normCut(div_uh, Thi);
        double max_err_div = maxNormCut(div_uh, Thi);

        fct_t xi_error(Nh, xiexact);
        fct_t u_error(Rh, uexact);
        fct_t omega_error(Nh, omegaexact);
        fct_t p_error(Ph, pexact);

#elif defined(fitted)

        fct_t xi_h(N, data_xi);
        fct_t u_h(R, data_u);
        fct_t p_h(P, data_p);
        fct_t omega_h(N);
        std::copy(data_xi.begin(), data_xi.end(), omega_h.v.begin());
        fct_t j_exact(N, jexact);

        for (size_t i = 0; i < omega_h.v.size(); ++i) {
            omega_h.v[i] = -omega_h.v[i]/k + j_exact.v[i]/(k*eps);
        }

        auto duhxdx = dx(u_h.expr(0));
        auto duhydy = dy(u_h.expr(1));
        auto duhzdz = dz(u_h.expr(2));
        auto div_uh = duhxdx + duhydy + duhzdz;
        
        double err_xi   = L2norm(xi_h, xiexact_fitted, 0, 3);
        double err_u       = L2norm(u_h, uexact_fitted, 0, 3);
        double err_omega   = L2norm(omega_h, omegaexact_fitted, 0, 3);
        double err_p       = L2norm(p_h, pexact_fitted, 0, 1);
        double err_div     = L2norm(div_uh, zero_function, Th);
        double max_err_div = maxNorm(div_uh, Th);

        fct_t xi_error(N, xiexact);
        fct_t u_error(R, uexact);
        fct_t omega_error(N, omegaexact);
        fct_t p_error(P, pexact);

#endif

        std::transform(xi_error.v.begin(), xi_error.v.end(), xi_h.v.begin(), xi_error.v.begin(), std::minus<double>()); 
        std::transform(u_error.v.begin(), u_error.v.end(), u_h.v.begin(), u_error.v.begin(), std::minus<double>()); 
        std::transform(omega_error.v.begin(), omega_error.v.end(), omega_h.v.begin(), omega_error.v.begin(), std::minus<double>()); 
        std::transform(p_error.v.begin(), p_error.v.end(), p_h.v.begin(), p_error.v.begin(), std::minus<double>()); 
        
        xi_L2[j]      = err_xi;
        u_L2[j]       = err_u;
        omega_L2[j]   = err_omega;
        p_L2[j]       = err_p;
        div_uh_L2[j]  = err_div;
        div_uh_max[j] = max_err_div;


        if (MPIcf::IamMaster()) {
            std::cout << "L2 error xi = " << err_xi << '\n';
            std::cout << "L2 error u = " << err_u << '\n';
            std::cout << "L2 error omega = " << err_omega << '\n';
            std::cout << "L2 error p = " << err_p << '\n';
            std::cout << "L2 error div(u) = " << err_div << '\n';
            std::cout << "Max error div(u) = " << max_err_div << '\n';
        }
        if (j > 0) {
            conv_xi[j] = std::log(err_xi / xi_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
            conv_u[j] = std::log(err_u / u_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
            conv_omega[j] = std::log(err_omega / omega_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
            conv_p[j] = std::log(err_p / p_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
        }

        if (MPIcf::IamMaster()) {
        #if defined(unfitted)
            Paraview<mesh_t> writer(Thi, path_output_figures + "3field_nitsche" + std::to_string(j) + ".vtk");
        #else
            Paraview<mesh_t> writer(Th, path_output_figures + "3field_nitsche" + std::to_string(j) + ".vtk");
        #endif
            writer.add(xi_h, "xi_h", 0, 3);
            writer.add(u_h, "u_h", 0, 3);
            writer.add(omega_h, "omega_h", 0, 3);
            writer.add(p_h, "p_h", 0, 1);

            writer.add(xi_error, "xi_h_error", 0, 3);
            writer.add(u_error, "u_h_error", 0, 3);
            writer.add(omega_error, "omega_h_error", 0, 3);
            writer.add(p_error, "p_h_error", 0, 1);

            writer.add(xi_exact, "xi_exact", 0, 3);
            writer.add(u_exact, "u_exact", 0, 3);
            writer.add(omega_exact, "u_exact", 0, 3);
            writer.add(p_exact, "p_exact", 0, 1);

            writer.add(fabs(div_uh), "div_uh");

            // writer.add(normal_phi, "normal_phi", 0, 3);
        }

        nx = 2 * nx - 1;
        ny = 2 * ny - 1;
        nz = 2 * nz - 1;

    }


    if (MPIcf::IamMaster()) {
        std::cout << std::setprecision(16);
        std::cout << '\n';
        std::cout << "xi_L2 = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << xi_L2.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        std::cout << '\n';
        std::cout << "u_L2 = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << u_L2.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        std::cout << '\n';
        std::cout << "omega_L2 = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << omega_L2.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        std::cout << '\n';
        std::cout << "p_L2 = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << p_L2.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        // print out the convergence rates
        std::cout << '\n';
        std::cout << "conv_xi = [";
        for (int i = 1; i < iterations; i++) {

            std::cout << conv_xi.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        std::cout << '\n';
        std::cout << "conv_u = [";
        for (int i = 1; i < iterations; i++) {

            std::cout << conv_u.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';


        std::cout << '\n';
        std::cout << "conv_omega = [";
        for (int i = 1; i < iterations; i++) {

            std::cout << conv_omega.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';


        std::cout << '\n';
        std::cout << "conv_p = [";
        for (int i = 1; i < iterations; i++) {

            std::cout << conv_p.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';


        std::cout << '\n';
        std::cout << "div_uh_L2 = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << div_uh_L2.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';


        std::cout << '\n';
        std::cout << "div_uh_max = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << div_uh_max.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

        std::cout << '\n';
        std::cout << "h = [";
        for (int i = 0; i < iterations; i++) {

            std::cout << hs.at(i);
            if (i < iterations - 1) {
                std::cout << ", ";
            }
        }
        std::cout << "]" << '\n';
        std::cout << '\n';

    }   
    return 0;
}
