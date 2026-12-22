// Dependencies
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <memory>
#include <vector>
#include <filesystem>
#if defined(CUTFEM_HAS_GMSH)
#include <gmsh.h>
#endif
#include "cutfem.hpp"

using namespace globalVariable; // to access some globally defined constants

// Maxwell cavity eigenvalue problem A x = k^2 B x for a sphere or a spherical shell,
//
//     curl(eps^{-1} mu^{-1} curl u) = k^2 u  in Omega,
//
// discretized by the wave, Kikuchi and three-field formulations of the paper, on a mesh
// cut by the level set (unfitted) or on a fitted mesh. The driver assembles A and B on a
// sequence of meshes and writes them to disk; the eigenvalues are computed by the Python
// script reproduce.py of this directory.
//
//     eigenvalues <geometry> <method> <bc> <output_dir> [levels] [mesh_dir]
//
// geometry  ball          |x - c| < pi/3, c = (pi/2, pi/2, pi/2), cut out of the mesh of [0,pi]^3
//           shell         pi/5 < |x - c| < pi/3, likewise
//           fitted_ball   the same ball on a fitted Gmsh mesh (the mesh is generated with the
//                         Gmsh SDK unless <mesh_dir>/ball_<level>.mesh exists)
//           fitted_shell  the same shell on the fitted mesh <mesh_dir>/spherical_shell_<level>.mesh
// method    wave | kikuchi | threefield | wave_lagrange (n x u = 0 by a Lagrange multiplier)
// bc        pec            n x u = 0, the PMC condition of the paper (the name is historical): weak
//                          by Nitsche's method, with p = 0 by a penalty for Kikuchi; natural for
//                          three-field. On fitted meshes the Nitsche terms act on the mesh boundary.
//           curl_bc        n x curl u = 0 and n . u = 0: natural for wave and Kikuchi (the Kikuchi
//                          multiplier has its mean fixed), Nitsche for three-field
//           pec_strong     fitted only: n x u = 0 (and p = 0 for Kikuchi) by eliminating the
//                          boundary DoFs; three-field has nothing to eliminate, use pec
//           pec_strong_p   fitted Kikuchi only: n x u = 0 by Nitsche's method, p = 0 strong
// levels    number of meshes, default 3. The background mesh has nx = 13, 25, 49, 97 points per
//           direction (h = pi/(nx - 1)); the shell meshes have h = pi/12, pi/24, pi/48.
//
// Output, in <output_dir>, for level j = 0, 1, ...:
//     matrix_A_<j>.dat, matrix_B_<j>.dat   triplets "i j value", 1-based
//     layout_<j>.dat                       number of DoFs, mesh size h, size of the field u
// Unfitted meshes keep the cut elements and add the patch (ghost-penalty) stabilizations with
// the parameters below. For the ball under pec, three more files are written for the
// eigenspace angles (reproduce.py angles): mass_<j>.dat, the L2(Omega) mass matrix of
// the primary field u (Ned0; RT0 for threefield), exact_<j>.bin, the L2 loads (u_m, phi_i)_Omega
// of the exact eigenfields u_m of BallModes, and gram_<j>.dat, their Gram matrix.
//
// Spherical shell, pec: n x u = 0 has a one-dimensional space of harmonic fields, spanned by the
// radial field h = (x - c)/|x - c|^3 (curl h = 0, div h = 0, n x h = 0), i.e. k^2 = 0 is an
// extra eigenvalue. The constraint (u_h, h_h)_Omega = 0, with h_h the interpolant of h in the
// space of u and the plain L2 product on Omega (no ghost term), is imposed as one multiplier row
// and column, [A m; m' 0] x = k^2 [B 0; 0 0] x with m_i = (h_h, phi_i)_Omega. The multiplier lives
// in a one-DoF space and is coupled by an ordinary addBilinear, which includes the coefficient
// h_h (addLagrangeMultiplier does not).
//
// Strong conditions on fitted meshes eliminate the constrained DoFs C from A x = k^2 B x:
// rows and columns of C are erased in A and B, A gets the diagonal 1 and B nothing, so that the
// DoFs of C are infinite eigenvalues and the free block is the pencil of the eliminated problem.
// (A unit diagonal in B would add the spurious eigenvalue k^2 = 1 for each constrained DoF.)

namespace Geometry {
    // Deliberately not const: as constants the compiler folds the level set differently (fused multiply-add),
    // which changes it by one ulp and the cut quadrature, hence the matrices, at the 1e-12 level.
    double radius = M_PI / 3.;                     // ball radius, outer radius of the shell
    double r_inner = M_PI / 5.;                    // inner radius of the shell

    double ball(double *P, int i) {                // level set, Omega = {phi > 0}
        double x = P[0] - M_PI / 2, y = P[1] - M_PI / 2, z = P[2] - M_PI / 2;
        return radius * radius - (x * x + y * y + z * z);
    }
    double shell(double *P, int i) {
        double x = P[0] - M_PI / 2, y = P[1] - M_PI / 2, z = P[2] - M_PI / 2;
        double r2 = x * x + y * y + z * z;
        return (r2 - r_inner * r_inner) * (radius * radius - r2);
    }
    double fitted(double *P, int i) { return 1.; } // fitted meshes: nothing is cut

    // Radial harmonic field of the shell, centred at c.
    double harmonic_field(double *P, int i) {
        const double X[3] = {P[0] - M_PI / 2, P[1] - M_PI / 2, P[2] - M_PI / 2};
        const double r = std::sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
        return X[i] / (r * r * r);
    }

    // Tetrahedral mesh of the ball of size h, written to filename.
    void generate_ball_mesh(double h, const std::string &filename) {
#if defined(CUTFEM_HAS_GMSH)
        gmsh::initialize();
        gmsh::option::setNumber("General.Terminal", 0);
        gmsh::model::add("ball");
        const int volume = gmsh::model::occ::addSphere(M_PI / 2, M_PI / 2, M_PI / 2, radius);
        gmsh::model::occ::synchronize();
        std::vector<std::pair<int, int>> boundary;
        gmsh::model::getBoundary({{3, volume}}, boundary, false, false);
        std::vector<int> surfaces;
        for (const auto &[dim, tag] : boundary) {
            if (dim == 2) surfaces.push_back(tag);
        }
        gmsh::model::addPhysicalGroup(2, surfaces, 1);
        gmsh::model::addPhysicalGroup(3, {volume}, 3);
        gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
        gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 0);
        gmsh::option::setNumber("Mesh.MeshSizeFromCurvature", 0);
        gmsh::option::setNumber("Mesh.MeshSizeMin", h);
        gmsh::option::setNumber("Mesh.MeshSizeMax", h);
        gmsh::model::mesh::generate(3);
        gmsh::write(filename);
        gmsh::finalize();
#else
        std::cerr << "No mesh " << filename << " and the driver was built without the Gmsh SDK" << '\n';
        std::exit(1);
#endif
    }
}

namespace BallModes {
    // Exact eigenfields of the ball under n x u = 0, for the eigenspace angles. With
    // s_l(x) = j_l(x)/x^l, x centred at c, and a harmonic polynomial P of degree l,
    //
    //     F       = k^l s_l(kr) x cross grad P,
    //     curl F  = -k^{l+2} s_{l+1}(kr) (l P x - r^2 grad P) - (l+1) k^l s_l(kr) grad P,
    //     curl curl F = k^2 F.
    //
    // TM modes, (r j_l(kr))' = 0 at r = R, have n x curl F = 0; TE modes, j_l(kR) = 0,
    // have n x F = 0. Under n x u = 0 the eigenfield is curl F (TM) or F (TE).
    struct Mode {
        const char *name;
        int l, p;       // degree and index of the harmonic polynomial
        double root;    // k R
        bool tm;
    };
    const Mode modes[] = {
        {"TM1", 1, 0, 2.7437072699922695, true}, {"TM1", 1, 1, 2.7437072699922695, true},
        {"TM1", 1, 2, 2.7437072699922695, true},
        {"TM2", 2, 0, 3.870238580222165, true},  {"TM2", 2, 1, 3.870238580222165, true},
        {"TM2", 2, 2, 3.870238580222165, true},  {"TM2", 2, 3, 3.870238580222165, true},
        {"TM2", 2, 4, 3.870238580222165, true},
        {"TE1", 1, 0, 4.493409457909063, false}, {"TE1", 1, 1, 4.493409457909063, false},
        {"TE1", 1, 2, 4.493409457909063, false},
    };
    const int nb_modes = sizeof(modes) / sizeof(Mode);

    // j_l(x)/x^l by its power series, accurate for the x <= 10 needed here.
    double s(int l, double x) {
        double term = 1.;
        for (int i = 1; i <= l; ++i) term /= 2 * i + 1;
        double sum = 0.;
        for (int n = 0; n < 40; ++n) {
            sum += term;
            term *= -x * x / (2. * (n + 1) * (2 * l + 2 * n + 3));
        }
        return sum;
    }

    // Harmonic polynomials: x, y, z for l = 1; xy, yz, xz, x^2 - y^2, x^2 + y^2 - 2z^2 for l = 2.
    void harmonic(int l, int p, const double *x, double &P, double *gradP) {
        gradP[0] = gradP[1] = gradP[2] = 0.;
        if (l == 1) {
            P = x[p];
            gradP[p] = 1.;
        } else if (p < 3) {
            const int a = (p == 1) ? 1 : 0, b = (p == 0) ? 1 : 2;
            P = x[a] * x[b];
            gradP[a] = x[b];
            gradP[b] = x[a];
        } else if (p == 3) {
            P = x[0] * x[0] - x[1] * x[1];
            gradP[0] = 2 * x[0]; gradP[1] = -2 * x[1];
        } else {
            P = x[0] * x[0] + x[1] * x[1] - 2 * x[2] * x[2];
            gradP[0] = 2 * x[0]; gradP[1] = 2 * x[1]; gradP[2] = -4 * x[2];
        }
    }

    // Component i of F (curl_F = false) or of curl F (curl_F = true).
    double F(const Mode &m, const double *X, int i, bool curl_F) {
        const double x[3] = {X[0] - M_PI / 2, X[1] - M_PI / 2, X[2] - M_PI / 2};
        const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], r = std::sqrt(r2);
        const double k = m.root / Geometry::radius;
        const int l = m.l;
        double P, g[3];
        harmonic(l, m.p, x, P, g);
        const double kl = std::pow(k, l), sl = s(l, k * r);
        if (!curl_F) {
            const double xg[3] = {x[1] * g[2] - x[2] * g[1], x[2] * g[0] - x[0] * g[2], x[0] * g[1] - x[1] * g[0]};
            return kl * sl * xg[i];
        }
        return -kl * k * k * s(l + 1, k * r) * (l * P * x[i] - r2 * g[i]) - (l + 1) * kl * sl * g[i];
    }

    // The eigenfield u under n x u = 0.
    double u(const Mode &m, const double *X, int i) { return F(m, X, i, m.tm); }
}


using mesh_t        = Mesh3;
using fun_test_t    = TestFunction<mesh_t>;
using fct_t         = FunFEM<mesh_t>;
using activemesh_t  = ActiveMesh<mesh_t>;
using interface_t   = InterfaceLevelSet<mesh_t>;
using fespace_t     = GFESpace<mesh_t>;
using cut_fespace_t = CutFESpace<mesh_t>;
using cutfem_t      = CutFEM<mesh_t>;


int main(int argc, char **argv) {

    if (argc < 5) {
        std::cerr << "usage: eigenvalues <ball|shell|fitted_ball|fitted_shell> "
                     "<wave|kikuchi|threefield|wave_lagrange> <pec|curl_bc|pec_strong|pec_strong_p> "
                     "<output_dir> [levels] [mesh_dir]" << '\n';
        return 1;
    }
    const std::string geometry = argv[1], method = argv[2], bc = argv[3];
    const std::string output_dir = std::string(argv[4]) + "/";
    const int levels = (argc > 5) ? std::stoi(argv[5]) : 3;
    const std::string mesh_dir = (argc > 6) ? std::string(argv[6]) + "/" : output_dir;

    const bool fitted = (geometry == "fitted_ball" || geometry == "fitted_shell");
    const bool shell  = (geometry == "shell" || geometry == "fitted_shell");
    const bool curl_bc = (bc == "curl_bc");
    const bool strong  = (bc == "pec_strong" || bc == "pec_strong_p");
    const bool harmonic = shell && !curl_bc;             // (u_h, h_h)_Omega = 0
    const bool exact_modes = !shell && !curl_bc;         // files for the eigenspace angles

    const bool known = (geometry == "ball" || geometry == "shell" || fitted)
        && (method == "wave" || method == "kikuchi" || method == "threefield" || method == "wave_lagrange")
        && (bc == "pec" || curl_bc || strong)
        && !(strong && !fitted)                                   // strong conditions: fitted meshes
        && !(strong && method == "threefield")                    // nothing to eliminate
        && !(bc == "pec_strong_p" && method != "kikuchi")
        && !(strong && method == "wave_lagrange")
        && !(method == "wave_lagrange" && (curl_bc || fitted));   // n x u = 0 on the cut ball
    if (!known) {
        std::cerr << "unsupported combination " << geometry << ", " << method << ", " << bc << '\n';
        return 1;
    }

    MPIcf cfMPI(argc, argv);
    std::filesystem::create_directories(output_dir);

    const double eps = 1., mu = 1.;
    const double penalty    = 1e2;   // Nitsche penalty
    const double tau_curl   = 1e0;   // ghost penalties
    const double tau_mass   = 1e0;
    const double tau_p      = 1e0;
    const double tau_lambda = 1e0;   // wave_lagrange multiplier stabilization

    int nx = 13;
    for (int j = 0; j < levels; ++j) {
        std::cout << "--------------------------------------------" << '\n';
        std::cout << geometry << ", " << method << ", " << bc << ", level " << j << '\n';

        const double h = M_PI / (nx - 1);
        std::unique_ptr<mesh_t> Th_ptr;
        if (fitted) {
            const std::string file = mesh_dir + (shell ? "spherical_shell_" : "ball_") + std::to_string(j) + ".mesh";
            if (!shell && !std::filesystem::exists(file)) Geometry::generate_ball_mesh(h, file);
            Th_ptr = std::make_unique<mesh_t>(file, MeshFormat::mesh_gmsh);
        } else {
            Th_ptr = std::make_unique<mesh_t>(nx, nx, nx, 0., 0., 0., M_PI, M_PI, M_PI);
        }
        mesh_t &Th = *Th_ptr;
        std::cout << "h = " << h << "\n";

        fespace_t L(Th, DataFE<mesh_t>::P1);
        fct_t levelset(L, fitted ? Geometry::fitted : (shell ? Geometry::shell : Geometry::ball));
        interface_t interface(Th, levelset);

        activemesh_t Thi(Th);
        Thi.truncate(interface, -1);   // keep phi > 0

        Normal n;

        // One-DoF space of the multiplier of (u_h, h_h) = 0; it must outlive A and B.
        fespace_t C(Th, DataFE<mesh_t>::NumberSpace3D);
        cut_fespace_t Ch(Thi, C);

        const std::string tag = std::to_string(j);

        // Write A, B, the layout and, for the ball under pec, the files of the eigenspace
        // angles. Uh is the cut space of the primary field u, offset its first DoF in A.
        auto finish = [&](cutfem_t &A, cutfem_t &B, cut_fespace_t &Uh, int offset) {
            if (strong) {
                int n_constrained = 0;
                for (int i = 0; i < B.get_nb_dof(); ++i) {
                    if (B.rhs_[i] == 1.) {
                        B.mat_.erase(std::make_pair(i, i));
                        ++n_constrained;
                    }
                }
                std::cout << "constrained DoFs = " << n_constrained << '\n';
            }
            std::cout << "Number of DOFs = " << A.get_nb_dof() << '\n';
            matlab::Export(A.mat_, output_dir + "matrix_A_" + tag + ".dat");
            matlab::Export(B.mat_, output_dir + "matrix_B_" + tag + ".dat");

            std::ofstream layout_file(output_dir + "layout_" + tag + ".dat");
            layout_file << std::setprecision(16) << "n_A " << A.get_nb_dof() << "\nh " << h
                        << "\nn_u " << Uh.get_nb_dof() << "\nu_offset " << offset << "\n";

            if (!exact_modes) return;
            fun_test_t uu(Uh, 3, 0), vv(Uh, 3, 0);
            cutfem_t D(Uh);
            D.addBilinear(+ innerProduct(uu, vv), Thi);
            matlab::Export(D.mat_, output_dir + "mass_" + tag + ".dat");

            Lagrange3 lagrange_P2(2);
            fespace_t V2(Th, lagrange_P2);
            cut_fespace_t V2h(Thi, V2);
            fun_test_t z(V2h, 3, 0);

            const int M = BallModes::nb_modes;
            std::vector<std::unique_ptr<fct_t>> um;
            for (int m = 0; m < M; ++m) {
                const auto &mode = BallModes::modes[m];
                um.push_back(std::make_unique<fct_t>(V2h, [&](double *P, int i) { return BallModes::u(mode, P, i); }));
            }

            std::ofstream exact_file(output_dir + "exact_" + tag + ".bin", std::ios::binary);
            for (int m = 0; m < M; ++m) {
                cutfem_t load(Uh);
                load.addLinear(+ innerProduct(um[m]->exprList(), vv), Thi);
                exact_file.write(reinterpret_cast<const char *>(load.rhs_.data()), sizeof(double) * load.rhs_.size());
            }

            std::ofstream gram_file(output_dir + "gram_" + tag + ".dat");
            gram_file << std::setprecision(16);
            for (int a = 0; a < M; ++a) {
                cutfem_t G(V2h);
                G.addLinear(+ innerProduct(um[a]->exprList(), z), Thi);
                for (int b = 0; b < M; ++b) {
                    double gab = 0.;
                    for (size_t i = 0; i < G.rhs_.size(); ++i) gab += G.rhs_[i] * um[b]->v[i];
                    gram_file << gab << (b + 1 < M ? " " : "\n");
                }
            }
            for (int m = 0; m < M; ++m)
                gram_file << BallModes::modes[m].name << (m + 1 < M ? " " : "\n");
        };

        if (method == "wave") {

            fespace_t N(Th, DataFE<mesh_t>::Ned0);
            cut_fespace_t Nh(Thi, N);

            cutfem_t A(Nh), B(Nh);

            fun_test_t u(Nh, 3, 0), v(Nh, 3, 0);

            A.addBilinear(
                + innerProduct(1./eps/mu*curl(u), curl(v))
                , Thi
            );

            if (bc == "pec") {
                // Symmetric Nitsche imposition of n x u = 0
                A.addBilinear(
                    - innerProduct(1./eps/mu*curl(u), cross(n, v))
                    - innerProduct(1./eps/mu*cross(n, u), curl(v))
                    + innerProduct(cross(n, u), penalty/h*cross(n, v))
                    , interface
                );
                if (fitted) {
                    A.addBilinear(
                        - innerProduct(1./eps/mu*curl(u), cross(n, v))
                        - innerProduct(1./eps/mu*cross(n, u), curl(v))
                        + innerProduct(cross(n, u), penalty/h*cross(n, v))
                        , Thi
                        , INTEGRAL_BOUNDARY
                    );
                }
            }
            // curl_bc: no boundary terms. n x curl u = 0 is natural, and for k != 0 testing
            // with gradients gives n . u = 0 variationally.

            if (!strong) {
                A.addPatchStabilization(
                    + innerProduct(tau_curl*jump(curl(u)), jump(curl(v)))
                    , Thi
                );
            }

            B.addBilinear(
                + innerProduct(u, v)
                , Thi
            );
            if (!strong) {
                B.addPatchStabilization(
                    + innerProduct(tau_mass*jump(u), jump(v))
                    , Thi
                );
            }

            if (harmonic) {
                fct_t hh(Nh, Geometry::harmonic_field);
                fun_test_t xi(Ch, 1), chi(Ch, 1);
                const int n_c = A.get_nb_dof();
                A.add(Ch);
                B.add(Ch);
                A.addBilinear(
                    + innerProduct(xi, hh.exprList() * v)
                    + innerProduct(hh.exprList() * u, chi)
                    , Thi
                );
                A.mat_[std::make_pair(n_c, n_c)] = 0.;
                B.mat_[std::make_pair(n_c, n_c)] = 0.;
            }

            if (strong) {
                // A Ned0 DoF of a boundary edge is the tangential line integral, so setting it to
                // zero gives n x u = 0 on the face.
                fct_t zero_u(Nh), one_u(Nh);                      // all DoFs 0 / all DoFs 1
                std::fill(one_u.v.begin(), one_u.v.end(), 1.);
                A.setDirichletHcurl(zero_u, Thi);
                B.setDirichletHcurl(one_u, Thi);
            }

            finish(A, B, Nh, 0);

        } else if (method == "kikuchi") {

            fespace_t N(Th, DataFE<mesh_t>::Ned0);
            fespace_t P(Th, DataFE<mesh_t>::P1);
            cut_fespace_t Nh(Thi, N);
            cut_fespace_t Ph(Thi, P);

            cutfem_t A(Nh), B(Nh);
            A.add(Ph);
            B.add(Ph);

            fun_test_t u(Nh, 3, 0), v(Nh, 3, 0);
            fun_test_t p(Ph, 1, 0), q(Ph, 1, 0);

            A.addBilinear(
                + innerProduct(1./eps/mu*curl(u), curl(v))
                + innerProduct(grad(p), v)
                + innerProduct(u, grad(q))
                , Thi
            );

            if (bc == "pec") {
                // Nitsche imposition of n x u = 0, and p = 0 by penalty
                A.addBilinear(
                    - innerProduct(u*n, q)
                    - innerProduct(p, v*n)
                    - innerProduct(p, penalty/h*q)
                    - innerProduct(1./eps/mu*curl(u), cross(n, v))
                    - innerProduct(1./eps/mu*cross(n, u), curl(v))
                    + innerProduct(cross(n, u), penalty/h*cross(n, v))
                    , interface
                );
                if (fitted) {
                    A.addBilinear(
                        - innerProduct(u*n, q)
                        - innerProduct(p, v*n)
                        - innerProduct(p, penalty/h*q)
                        - innerProduct(1./eps/mu*curl(u), cross(n, v))
                        - innerProduct(1./eps/mu*cross(n, u), curl(v))
                        + innerProduct(cross(n, u), penalty/h*cross(n, v))
                        , Thi
                        , INTEGRAL_BOUNDARY
                    );
                }
            }

            // Ghost penalties: the curl jump and the gradient jump of p, no mixed terms.
            // curl_bc: no boundary terms. (u, grad q) = 0 for all q in H^1 gives div u = 0
            // and n . u = 0, so p lies in H^1/R; its mean is fixed by a multiplier below.
            if (!strong) {
                A.addPatchStabilization(
                    + innerProduct(tau_curl*jump(curl(u)), jump(curl(v)))
                    + innerProduct(tau_p*jump(grad(p)), jump(grad(q)))
                    , Thi
                );
            }

            B.addBilinear(
                + innerProduct(u, v)
                , Thi
            );
            if (!strong) {
                B.addPatchStabilization(
                    + innerProduct(tau_mass*jump(u), jump(v))
                    , Thi
                );
            }

            if (curl_bc) {
                // Zero-mean p: one multiplier row/column in A, a zero row/column in B.
                const int nb_dof_kikuchi = A.get_nb_dof();
                A.addLagrangeMultiplier(+ innerProduct(1, p), 0, Thi);
                A.mat_[std::make_pair(nb_dof_kikuchi, nb_dof_kikuchi)] = 0.;
                B.addLagrangeMultiplier(+ innerProduct(1, 0 * q), 0, Thi);
                B.mat_[std::make_pair(nb_dof_kikuchi, nb_dof_kikuchi)] = 0.;
            }

            if (harmonic) {
                fct_t hh(Nh, Geometry::harmonic_field);
                fun_test_t xi(Ch, 1), chi(Ch, 1);
                const int n_c = A.get_nb_dof();
                A.add(Ch);
                B.add(Ch);
                A.addBilinear(
                    + innerProduct(xi, hh.exprList() * v)
                    + innerProduct(hh.exprList() * u, chi)
                    , Thi
                );
                A.mat_[std::make_pair(n_c, n_c)] = 0.;
                B.mat_[std::make_pair(n_c, n_c)] = 0.;
            }

            if (strong) {
                fct_t zero_u(Nh), one_u(Nh), zero_p(Ph), one_p(Ph);
                std::fill(one_u.v.begin(), one_u.v.end(), 1.);
                std::fill(one_p.v.begin(), one_p.v.end(), 1.);
                if (bc == "pec_strong_p") {
                    // n x u = 0 weak: symmetric Nitsche on every mesh boundary face.
                    A.addBilinear(
                        - innerProduct(1./eps/mu*curl(u), cross(n, v))
                        - innerProduct(1./eps/mu*cross(n, u), curl(v))
                        + innerProduct(cross(n, u), penalty/h*cross(n, v))
                        , Thi
                        , INTEGRAL_BOUNDARY
                    );
                } else {
                    A.setDirichletHcurl(zero_u, Thi);
                    B.setDirichletHcurl(one_u, Thi);
                }
                A.setDirichletHone(zero_p, Thi);
                B.setDirichletHone(one_p, Thi);
            }

            finish(A, B, Nh, 0);

        } else if (method == "threefield") {

            // eps*mu*w = curl u, curl w + grad p = k^2 u, div u = 0.
            // n x u = 0 is natural: it is the dropped boundary term of (u, curl tau).
            // Under curl_bc, n x w = 0 and n . u = 0 are essential (Nitsche below).
            fespace_t N(Th, DataFE<mesh_t>::Ned0);   // w
            fespace_t R(Th, DataFE<mesh_t>::RT0);    // u
            fespace_t P(Th, DataFE<mesh_t>::P0);     // p
            cut_fespace_t Nh(Thi, N);
            cut_fespace_t Rh(Thi, R);
            cut_fespace_t Ph(Thi, P);

            cutfem_t A(Nh), B(Nh);
            A.add(Rh);
            A.add(Ph);
            B.add(Rh);
            B.add(Ph);

            fun_test_t w(Nh, 3, 0), tau(Nh, 3, 0);
            fun_test_t u(Rh, 3, 0), v(Rh, 3, 0);
            fun_test_t p(Ph, 1, 0), q(Ph, 1, 0);

            A.addBilinear(
                - innerProduct(eps*mu*w, tau)
                + innerProduct(u, curl(tau))
                + innerProduct(curl(w), v)
                + innerProduct(p, div(v))
                + innerProduct(div(u), q)
                , Thi
            );

            if (curl_bc) {
                // Symmetric Nitsche imposition of n x w = 0 and n . u = 0
                A.addBilinear(
                    - innerProduct(u, cross(n, tau))
                    - innerProduct(cross(n, w), v)
                    - innerProduct(cross(n, w), penalty/h*cross(n, tau))
                    + innerProduct(u*n, penalty/h*v*n)
                    , interface
                );
                if (fitted) {
                    A.addBilinear(
                        - innerProduct(u, cross(n, tau))
                        - innerProduct(cross(n, w), v)
                        - innerProduct(cross(n, w), penalty/h*cross(n, tau))
                        + innerProduct(u*n, penalty/h*v*n)
                        , Thi
                        , INTEGRAL_BOUNDARY
                    );
                }
            }

            A.addPatchStabilization(
                - innerProduct(tau_mass*jump(w), jump(tau))
                + innerProduct(tau_curl*jump(curl(w)), jump(v))
                + innerProduct(tau_curl*jump(u), jump(curl(tau)))
                + innerProduct(tau_p*jump(p), jump(div(v)))
                + innerProduct(tau_p*jump(div(u)), jump(q))
                , Thi
            );

            B.addBilinear(
                + innerProduct(u, v)
                , Thi
            );
            B.addPatchStabilization(
                + innerProduct(tau_mass*jump(u), jump(v))
                , Thi
            );

            if (harmonic) {
                fct_t hh(Rh, Geometry::harmonic_field);
                fun_test_t xi(Ch, 1), chi(Ch, 1);
                const int n_c = A.get_nb_dof();
                A.add(Ch);
                B.add(Ch);
                A.addBilinear(
                    + innerProduct(xi, hh.exprList() * v)
                    + innerProduct(hh.exprList() * u, chi)
                    , Thi
                );
                A.mat_[std::make_pair(n_c, n_c)] = 0.;
                B.mat_[std::make_pair(n_c, n_c)] = 0.;
            }

            finish(A, B, Rh, Nh.get_nb_dof());

        } else {   // wave_lagrange

            // n x u = 0 imposed by the multiplier lambda = eps^{-1} mu^{-1} curl u,
            // vector P0 on the cut elements, with a patch-jump stabilization.
            activemesh_t ThGamma(Th);
            ThGamma.createSurfaceMesh(interface);

            fespace_t N(Th, DataFE<mesh_t>::Ned0);
            LagrangeDC3 vector_P0(1);
            fespace_t M(Th, vector_P0);
            cut_fespace_t Nh(Thi, N);
            cut_fespace_t Mh(ThGamma, M);

            cutfem_t A(Nh), B(Nh);
            A.add(Mh);
            B.add(Mh);

            fun_test_t u(Nh, 3, 0), v(Nh, 3, 0);
            fun_test_t lambda(Mh, 3, 0), eta(Mh, 3, 0);

            A.addBilinear(
                + innerProduct(1./eps/mu*curl(u), curl(v))
                , Thi
            );
            A.addBilinear(
                - innerProduct(lambda, cross(n, v))
                - innerProduct(cross(n, u), eta)
                , interface
            );
            A.addPatchStabilization(
                + innerProduct(tau_curl*jump(curl(u)), jump(curl(v)))
                , Thi
            );
            A.addPatchStabilization(
                - innerProduct(tau_lambda/h*jump(lambda), jump(eta))
                , ThGamma
            );

            B.addBilinear(
                + innerProduct(u, v)
                , Thi
            );
            B.addPatchStabilization(
                + innerProduct(tau_mass*jump(u), jump(v))
                , Thi
            );

            finish(A, B, Nh, 0);
        }

        nx = 2 * nx - 1;
    }

    return 0;
}
