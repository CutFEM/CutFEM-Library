// Dependencies
#include <cmath>
#include <cassert>
#include <algorithm>
#include <array>
#include <iomanip>
#include <span>
#include <string>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <gmsh.h>
#include "cutfem.hpp"


using namespace globalVariable; // to access some globally defined constants


namespace Sphere {

    double k   = 1.;
    double eps = 1.;
    double mu  = 1.;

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
    }

    double fitted_sphere_mesh_size(const int refinement) {
        return 0.20 / std::pow(2., refinement);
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

    double curluexact(double *P, int i, int dom) {
        double x = P[0], y = P[1], z = P[2];

        if (i == 0)
            return -(2*pi*pi*sin(pi*y)*sin(pi*z))/k;
        else if (i == 1)
            return -(2*pi*pi*sin(pi*x)*sin(pi*z))/k;
        else 
            return -(2*pi*pi*sin(pi*x)*sin(pi*y))/k;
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

    // Do not touch
#if defined(fitted)
    method = "fitted";
#elif defined(unfitted)
    method = "unfitted";
#else
#error "No method defined"
#endif

    MPIcf cfMPI(argc, argv);

    std::string path_output_data("../output_files/maxwell/sphere_source/data/");
    std::string path_output_figures("../output_files/maxwell/sphere_source/paraview/");    

    if (MPIcf::IamMaster()) {
        std::filesystem::create_directories(path_output_data);
        std::filesystem::create_directories(path_output_figures);
    }

    const size_t iterations = 4;   // number of mesh refinements
    size_t nx = 6;
    size_t ny = 6;
    size_t nz = 6;


    std::array<double, iterations> omega_L2{}, u_L2{}, p_L2{}, div_uh_max{}, div_uh_L2{}, hs{}, n_dofs{}, conv_omega{}, conv_u{}, conv_p{}, n_elems{};

    const std::string solver_name("mumps");

    // Iterate over mesh sizes
    for (int j = 0; j < iterations; ++j) {
        if (iterations > 1) {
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
        const double h = Th.get_largest_mesh_size();
    #endif


        std::cout << "h = " << h << "\n";
        hs.at(j)  = h;

        fespace_t N(Th, DataFE<mesh_t>::Ned0_scaled_edge);
        // fespace_t N(Th, DataFE<mesh_t>::Ned0);
        fespace_t P(Th, DataFE<mesh_t>::P1);
        Lagrange3 lagrange_space(2);
        fespace_t V(Th, lagrange_space);
        fespace_t P_int(Th, DataFE<mesh_t>::P2);

        n_elems[j] = Th.get_nb_element();


    #if defined(unfitted)
        fespace_t L(Th, DataFE<mesh_t>::P1);
        fct_t levelset(L, phi);
        interface_t interface(Th, levelset);

        activemesh_t Thi(Th);
        Thi.truncate(interface, -1);

        cut_fespace_t Vh(Thi, V);
        cut_fespace_t Nh(Thi, N);
        cut_fespace_t Ph(Thi, P);
        cut_fespace_t Lh(Thi, L);

        cutfem_t maxwell(Nh);
        maxwell.add(Ph);
        
        size_t nb_dofs_u = Nh.get_nb_dof();
        int nb_dofs_p = Ph.get_nb_dof();
        
        fct_t curlj_func(Vh, curlj);
        fct_t fp_func(Vh, fp);
        fct_t omega_exact(Vh, omegaexact);
        fct_t curl_u_exact(Vh, curluexact);
        fct_t u_exact(Vh, uexact);
        fct_t p_exact(P_int, pexact);
        fct_t j_exact(Vh, jexact);

        fun_test_t u(Nh, 3, 0), v(Nh, 3, 0);
        fun_test_t p(Ph, 1, 0), q(Ph, 1, 0);

        n_elems[j] = Thi.get_nb_element();

    #else        

        int nb_dofs_u = N.get_nb_dof();
        int nb_dofs_p = P.get_nb_dof();

        fem_t maxwell(N);
        maxwell.add(P);

        fct_t curlj_func(V, curlj);
        fct_t fp_func(V, fp);
        fct_t omega_exact(V, omegaexact);
        fct_t curl_u_exact(V, curluexact);
        fct_t u_exact(V, uexact);
        fct_t p_exact(P, pexact);
        fct_t j_exact(V, jexact);

        fun_test_t u(N, 3, 0), v(N, 3, 0);
        fun_test_t p(P, 1, 0), q(P, 1, 0);

    #endif

        n_dofs[j] = nb_dofs_u + nb_dofs_p;

        Normal n;


        maxwell.addBilinear(
            + innerProduct(1./mu/eps*curl(u), curl(v))
            - innerProduct(k*k*u, v)
            + innerProduct(grad(p), v)
            + innerProduct(u, grad(q))
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        maxwell.addLinear(
            + innerProduct(curlj_func.exprList(), 1./eps*v)
            + innerProduct(fp_func.exprList(), v)
        #if defined(unfitted)
            , Thi
        #else
            , Th
        #endif
        );

        maxwell.addLinear(
            - innerProduct(cross(n, curl_u_exact), 1./eps/mu*v)
        #if defined(unfitted)
            , interface
        #else
            , Th
            , INTEGRAL_BOUNDARY
        #endif            
        );

        // maxwell.addLinear(
        //     + innerProduct(div_omega_exact.expr(), 1./eps/k*q)
        //     , interface
        // );

    #if defined(unfitted)

        double lambda_p = 500;
        maxwell.addBilinear( 
            - innerProduct(p, v*n)
            - innerProduct(u*n, q)
            - innerProduct(p, lambda_p/h*q)
            , interface
        );

        
        // maxwell.addLinear(
        //     - innerProduct(p_exact.expr(), v*n)
        //     - innerProduct(p_exact.expr(), lambda_p/h*q),
        //     interface
        // );

        const double tau_a  = 1e0;
        const double tau_b  = 1e0;
        const double tau_pg = 1e0;


        maxwell.addPatchStabilization(
            - innerProduct(tau_a * jump(u), jump(v)) 
            + innerProduct(tau_a * jump(curl(u)), jump(curl(v)))
            + innerProduct(tau_pg * jump(grad(p)), jump(grad(q)))
            , Thi
        );

    #else

        // Strong (essential) Dirichlet BC on p on the outer fitted boundary.
        // The combined system is [N | P], so the p block starts at dof offset nb_dofs_u.
        BoundaryDirichlet<mesh_t> bc_p(P);                                       // all boundary labels of the fitted mesh
        bc_p.apply_inhomogeneous(maxwell.mat_, nb_dofs_u);                       // zero the p rows, set diagonal to 1
        bc_p.apply(maxwell.rhs_, p_exact, nb_dofs_u);                            // impose exact p at boundary dofs
        bc_p.finalize_inhomogeneous(maxwell.mat_, maxwell.rhs_, nb_dofs_u);      // column elimination -> keep symmetry

    #endif

        matlab::Export(maxwell.mat_, path_output_data + "matrix_kikuchi_neumann_" + method + "_" + std::to_string(j) + ".dat");

        maxwell.solve(solver_name);

        std::span<double> data_u = std::span<double>(maxwell.rhs_.data(), nb_dofs_u);
        std::span<double> data_p = std::span<double>(maxwell.rhs_.data() + nb_dofs_u, nb_dofs_p);


        // We store omega_R = Im(omega_complex), where omega_complex = i*omega_R.
        // From mu^{-1} curl(u) = i*k*eps*omega_complex + j,
        // we get:
        //     k*omega_R = eps^{-1}*j - eps^{-1}*mu^{-1}*curl(u).
    #if defined(unfitted)
        fct_t u_h(Nh, data_u);
        fct_t p_h(Ph, data_p);

        cutfem_t l2_projection(Nh);

        fun_test_t omega(Nh, 3, 0), tau(Nh, 3, 0);

        l2_projection.addPatchStabilization(
            + innerProduct(0.01 * pow(h, 0) * jump(omega), jump(tau)) 
            , Thi
        );

        l2_projection.addBilinear(
            + innerProduct(k*omega, tau)
            , Thi
        );

        l2_projection.addLinear(
            + innerProduct(j_exact.exprList(), 1./eps*tau)
            , Thi
        );

        l2_projection.addLinear(
            - innerProduct(curl(u_h), 1./eps/mu * tau)
            , Thi
        );

        matlab::Export(l2_projection.mat_, path_output_data + "matrix_l2_proj_" + method + "_" + std::to_string(j) + ".dat");

        l2_projection.solve();

        std::span<double> data_omega = std::span<double>(l2_projection.rhs_.data(), nb_dofs_u);
        fct_t omega_h(Nh, data_omega);
    #else
        fct_t u_h(N, data_u);
        fct_t p_h(P, data_p);

        // komega = 1/eps ij - 1/eps/mu curl(iu)

        fem_t l2_projection(N);

        fun_test_t omega(N, 3, 0), tau(N, 3, 0);

        l2_projection.addBilinear(
            + innerProduct(k*omega, tau)
            , Th
        );

        l2_projection.addLinear(
            // + innerProduct(1., 1./eps*tau)
            + innerProduct(j_exact.exprList(), 1./eps*tau)
            , Th
        );

        l2_projection.addLinear(
            - innerProduct(curl(u_h), 1./eps/mu * tau)
            , Th
        );

        l2_projection.solve();

        std::span<double> data_omega = std::span<double>(l2_projection.rhs_.data(), nb_dofs_u);
        fct_t omega_h(N, data_omega);

    #endif

        const auto duhxdx = dx(u_h.expr(0));
        const auto duhydy = dy(u_h.expr(1));
        const auto duhzdz = dz(u_h.expr(2));
        const auto div_uh = duhxdx + duhydy + duhzdz;

        
    #if defined(unfitted)
        const double err_omega   = L2normCut(omega_h, omegaexact, 0, 3);
        const double err_u       = L2normCut(u_h, uexact, 0, 3);
        const double err_p       = L2normCut(p_h, pexact, 0, 1);
        const double err_div     = L2normCut(div_uh, Thi);
        const double max_err_div = maxNormCut(div_uh, Thi);

        fct_t omega_error(Nh, omegaexact);
        fct_t u_error(Nh, uexact);
        fct_t p_error(Ph, pexact);
        
        std::transform(omega_error.v.begin(), omega_error.v.end(), omega_h.v.begin(), omega_error.v.begin(), std::minus<double>());
        std::transform(u_error.v.begin(), u_error.v.end(), u_h.v.begin(), u_error.v.begin(), std::minus<double>());
        std::transform(p_error.v.begin(), p_error.v.end(), p_h.v.begin(), p_error.v.begin(), std::minus<double>());


    #else
        const double err_omega   = L2norm(omega_h, omegaexact_fitted, 0, 3);
        const double err_u       = L2norm(u_h, uexact_fitted, 0, 3);
        const double err_p       = L2norm(p_h, pexact_fitted, 0, 1);
        const double err_div     = L2norm(div_uh, zero_function, Th);
        const double max_err_div = maxNorm(div_uh, Th);

        fct_t omega_error(N, omegaexact);
        fct_t u_error(N, uexact);
        fct_t p_error(P, pexact);
        
        std::transform(omega_error.v.begin(), omega_error.v.end(), omega_h.v.begin(), omega_error.v.begin(), std::minus<double>());
        std::transform(u_error.v.begin(), u_error.v.end(), u_h.v.begin(), u_error.v.begin(), std::minus<double>());
        std::transform(p_error.v.begin(), p_error.v.end(), p_h.v.begin(), p_error.v.begin(), std::minus<double>());
    #endif


        omega_L2[j]   = err_omega;
        u_L2[j]       = err_u;
        p_L2[j]       = err_p;
        div_uh_L2[j]  = err_div;
        div_uh_max[j] = max_err_div;
        
        std::cout << "L2 error omega = " << err_omega << '\n';
        std::cout << "L2 error u = " << err_u << '\n';
        std::cout << "L2 error p = " << err_p << '\n';
        std::cout << "L2 error div(u) = " << err_div << '\n';
        std::cout << "Max error div(u) = " << max_err_div << '\n';

        if (j > 0) {
            conv_omega[j] = std::log(err_omega / omega_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
            conv_u[j] = std::log(err_u / u_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
            conv_p[j] = std::log(err_p / p_L2[j - 1]) / std::log(hs[j] / hs[j - 1]);
        }

    #if defined(unfitted)
        Paraview<mesh_t> writer(Thi, path_output_figures + "kikuchi_neumann_" + method + std::to_string(j) + ".vtk");
    #else
        Paraview<mesh_t> writer(Th, path_output_figures +  "kikuchi_neumann_" + method + std::to_string(j) + ".vtk");
    #endif
        writer.add(omega_h, "omega_h", 0, 3);
        writer.add(u_h, "u_h", 0, 3);
        writer.add(p_h, "p_h", 0, 1);

        writer.add(omega_exact, "omega_exact", 0, 3);
        writer.add(u_exact, "u_exact", 0, 3);
        writer.add(p_exact, "p_exact", 0, 1);

        writer.add(omega_error, "omega_h_error", 0, 3);
        writer.add(u_error, "u_h_error", 0, 3);
        writer.add(p_error, "p_h_error", 0, 1);

        nx = 2 * nx - 1;
        ny = 2 * ny - 1;
        nz = 2 * nz - 1;

    }


    std::cout << std::setprecision(16);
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


    std::cout << '\n';
    std::cout << "n_elems = [";
    for (int i = 0; i < iterations; i++) {

        std::cout << n_elems.at(i);
        if (i < iterations - 1) {
            std::cout << ", ";
        }
    }
    std::cout << "]" << '\n';
    std::cout << '\n';

    std::cout << '\n';
    std::cout << "n_dofs = [";
    for (int i = 0; i < iterations; i++) {

        std::cout << n_dofs.at(i);
        if (i < iterations - 1) {
            std::cout << ", ";
        }
    }
    std::cout << "]" << '\n';
    std::cout << '\n';

    return 0;
}
