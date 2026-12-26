// Adapted from the Hermes2D tutorial. See NOTICE.md and LICENSE.
#define H2D_REPORT_INFO
#include "hermes_io.h"

// PDE: Laplace equation -Laplace u = 0 (this equation describes, among
// many other things, also stationary heat transfer in a homogeneous linear
// material).
//
// BC: u = T1 ... fixed temperature on Gamma_3 (Dirichlet)
//     du/dn = 0 ... insulated wall on Gamma_2 and Gamma_4 (Neumann)
//     -du/dn = H*(u - T0) ... heat flux on Gamma_1 (Newton)
//
// Note that the last BC can be written in the form  du/dn + H*u = H*T0.
//

int P_INIT = 5;            // Uniform polynomial degree of all mesh elements.
int UNIFORM_REF_LEVEL = 7; // Number of initial uniform mesh refinements.
int CORNER_REF_LEVEL = 12; // Number of mesh refinements towards the re-entrant corner.

// Problem parameters.
double T1 = 30.0; // Prescribed temperature on Gamma_3.
double T0 = 20.0; // Outer temperature on Gamma_1.
double H = 0.05;  // Heat transfer coefficient on Gamma_1.

// Boundary markers.
const int NEWTON_BDY = 1;

// Boundary condition types.
BCType bc_types(int marker) { return (marker == 3) ? BC_ESSENTIAL : BC_NATURAL; }

// Essential (Dirichlet) boundary condition values.
scalar essential_bc_values(int ess_bdy_marker, double x, double y) { return T1; }

// Weak forms.
#include "forms.cpp"

int main(int argc, char *argv[]) try {
    // Load the mesh.
    Mesh mesh;
    H2DReader mloader;
    mloader.load("domain.mesh", &mesh);

    // Perform initial mesh refinements.
    for (int i = 0; i < UNIFORM_REF_LEVEL; i++)
        mesh.refine_all_elements();
    mesh.refine_towards_vertex(3, CORNER_REF_LEVEL);

    // Create an H1 space with default shapeset.
    H1Space space(&mesh, bc_types, essential_bc_values, P_INIT);
    int ndof = get_num_dofs(&space);
    info("ndof = %d", ndof);

    // Initialize the weak formulation.
    WeakForm wf;
    wf.add_matrix_form(callback(bilinear_form));
    wf.add_matrix_form_surf(callback(bilinear_form_surf), NEWTON_BDY);
    wf.add_vector_form_surf(callback(linear_form_surf), NEWTON_BDY);
    return h2d_io::run(argc, argv, wf, Tuple<Space *>(&space), "temperature");
} catch (const std::exception &e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
