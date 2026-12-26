#pragma once
#include <cstdint>
#include <fstream>
#include <vector>
#include <stdexcept>
#include <cmath>
#include "hermes2d.h"

namespace h2d_io {
template <class T> void write(std::ofstream &out, const T *p, size_t count) {
    out.write(reinterpret_cast<const char *>(p), sizeof(T) * count);
}

// Keep explicit zeros. Both the matrix and RHS include the boundary conditions.
inline void assemble(WeakForm &form, Tuple<Space *> spaces, const char *path) {
    LinearProblem problem(&form, spaces);
    int n = get_num_dofs(spaces);
    CooMatrix entries(n, false);
    AVector rhs(n);
    problem.assemble(&entries, &rhs, false);
    CSRMatrix matrix(&entries);
    int nz = matrix.get_nnz();
    auto ptr = matrix.get_Ap();
    if (matrix.get_size() != n || ptr[0] != 0 || ptr[n] != nz)
        throw std::runtime_error("Invalid assembled system");
    std::vector<int64_t> row(ptr, ptr + n + 1);
    int64_t header[] = {n, nz, 8};
    std::ofstream out(path, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    write(out, header, 3);
    write(out, row.data(), n + 1);
    write(out, matrix.get_Ai(), nz);
    write(out, matrix.get_Ax(), nz);
    write(out, rhs.get_c_array(), n);
    out.close();
    std::cout << "CSR n=" << n << " nnz=" << nz << std::endl;
}

// Rebuild the same global DOF numbering before interpreting the solution.
// The elastic case exports its y component, the other two export a scalar.
inline void field(Tuple<Space *> spaces, const char *input, const char *output, const char *label) {
    int n = 0;
    for (auto part : spaces)
        n += part->assign_dofs(n);
    AVector coeff(n);
    std::ifstream in(input, std::ios::binary);
    in.read(reinterpret_cast<char *>(coeff.get_c_array()), sizeof(double) * n);
    if (!in || in.peek() != EOF)
        throw std::runtime_error("Unexpected solution length");
    Solution sln;
    sln.set_fe_solution(spaces.back(), &coeff);
    Linearizer lin;
    lin.process_solution(&sln, H2D_FN_VAL_0, H2D_EPS_HIGH);
    const int nv = lin.get_num_vertices(), nt = lin.get_num_triangles();
    auto v = lin.get_vertices();
    auto t = lin.get_triangles();
    std::ofstream out(output);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.precision(17);
    out << "# vtk DataFile Version 3.0\nHermes2D / PanguLU\nASCII\nDATASET POLYDATA\nPOINTS " << nv
        << " double\n";
    for (int i = 0; i < nv; i++)
        out << v[i][0] << " " << v[i][1] << " 0\n";
    out << "POLYGONS " << nt << " " << 4 * nt << "\n";
    for (int i = 0; i < nt; i++)
        out << "3 " << t[i][0] << " " << t[i][1] << " " << t[i][2] << "\n";
    out << "POINT_DATA " << nv << "\nSCALARS " << label << " double 1\nLOOKUP_TABLE default\n";
    for (int i = 0; i < nv; i++) {
        if (!std::isfinite(v[i][2]))
            throw std::runtime_error("Non-finite field");
        out << v[i][2] << "\n";
    }
    out.close();
    std::cout << "FIELD " << label << " vertices=" << nv << " triangles=" << nt << std::endl;
}

inline int run(int argc, char **argv, WeakForm &form, Tuple<Space *> spaces, const char *label) {
    if (argc == 3 && std::string(argv[1]) == "assemble")
        assemble(form, spaces, argv[2]);
    else if (argc == 4 && std::string(argv[1]) == "field")
        field(spaces, argv[2], argv[3], label);
    else {
        std::cerr << "Use assemble system.bin or field solution.bin field.vtk\n";
        return 2;
    }
    return 0;
}
} // namespace h2d_io
