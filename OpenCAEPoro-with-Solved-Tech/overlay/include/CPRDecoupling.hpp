#ifndef OCP_CPR_DECOUPLING_HPP
#define OCP_CPR_DECOUPLING_HPP
#include <vector>
namespace ocp_cpr {
void TransformBsr3(const std::vector<int>& rows, const std::vector<int>& columns,
                  const std::vector<double>& values, const std::vector<double>& rhs,
                  std::vector<double>& matrix, std::vector<double>& outRhs,
                  std::vector<double>& columnSums);
void ValidateAgainstLegacy(const std::vector<int>& rows, const std::vector<int>& columns,
                  const std::vector<double>& values, const std::vector<double>& rhs,
                  const std::vector<double>& matrix, const std::vector<double>& outRhs);
}
#endif
