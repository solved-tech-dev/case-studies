// Adapted from the Hermes2D tutorial. See NOTICE.md and LICENSE.
#define H2D_REPORT_INFO
#define H2D_REPORT_FILE "application.log"
#include "hermes_io.h"

// PDE: Lame equations of linear elasticity.
//
// BC: traction (f_0, f_1) on Gamma_3, zero traction on the free edges,
//     u_1 = 0 and u_2 = 0 on Gamma_1.
//

const int P_INIT = 4; // Initial polynomial degree of all elements.

// Problem parameters.
const double E = 200e9;                                     // Young modulus (steel).
const double nu = 0.3;                                      // Poisson ratio.
const double f_0 = 0;                                       // External force in x-direction.
const double f_1 = 1e4;                                     // External force in y-direction.
const double lambda = (E * nu) / ((1 + nu) * (1 - 2 * nu)); // First Lame constant.
const double mu = E / (2 * (1 + nu));                       // Second Lame constant.

// Boundary marker (external force).
const int GAMMA_3_BDY = 3;

// Boundary condition types.
BCType bc_types(int marker) { return (marker == 1) ? BC_ESSENTIAL : BC_NATURAL; }

// Essential (Dirichlet) boundary condition values.
scalar essential_bc_values(int ess_bdy_marker, double x, double y) { return 0; }

// Weak forms.
#include "forms.cpp"

int main(int argc, char *argv[]) try {
    // Load the mesh.
    Mesh mesh;
    H2DReader mloader;
    mloader.load("sample.mesh", &mesh);

    // Perform uniform mesh refinement.
    for (int k = 0; k < 6; ++k)
        mesh.refine_all_elements();

    // Create x- and y- displacement space using the default H1 shapeset.
    H1Space u_space(&mesh, bc_types, essential_bc_values, P_INIT);
    H1Space v_space(&mesh, bc_types, essential_bc_values, P_INIT);
    info("ndof = %d.", get_num_dofs(Tuple<Space *>(&u_space, &v_space)));

    // Initialize the weak formulation.
    WeakForm wf(2);
    wf.add_matrix_form(0, 0, callback(bilinear_form_0_0), H2D_SYM); // Note that only one symmetric part is
    wf.add_matrix_form(0, 1, callback(bilinear_form_0_1), H2D_SYM); // added in the case of symmetric bilinear
    wf.add_matrix_form(1, 1, callback(bilinear_form_1_1), H2D_SYM); // forms.
    wf.add_vector_form_surf(0, callback(linear_form_surf_0), GAMMA_3_BDY);
    wf.add_vector_form_surf(1, callback(linear_form_surf_1), GAMMA_3_BDY);
    return h2d_io::run(argc, argv, wf, Tuple<Space *>(&u_space, &v_space), "displacement_y");
} catch (const std::exception &e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
