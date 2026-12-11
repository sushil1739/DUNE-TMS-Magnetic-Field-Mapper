#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>

using Vec = std::array<double, 3>;
constexpr int N = 12;

// Exact kernel from the inspected EDepSimInterpolator.cc
double kernel(double s) {
    double z = std::abs(s);
    if (0 <= z && z < 1)
        return 1 + 0.5*z*z*(3*z - 5);
    if (1 < z && z < 2)
        return 2 - z*(4 + 0.5*z*(z - 5));
    return 0;
}

// Synthetic 3D vector field; no dependencies on mapper files.
Vec sample(int i, int j, int k, bool constant) {
    if (constant) return {1.25, -0.8, 0.4};
    return {
        0.2 + 0.03*i + 0.01*k,
        -0.4 + 0.02*j - 0.005*k,
        0.1 + 0.01*i*j
    };
}

Vec interpolate(double x, double y, double z,
                bool clamp, bool constant) {
    Vec result{0, 0, 0};

    int ix = static_cast<int>(std::floor(x));
    int iy = static_cast<int>(std::floor(y));
    int iz = static_cast<int>(std::floor(z));

    for (int i = ix-1; i <= ix+2; ++i)
    for (int j = iy-1; j <= iy+2; ++j)
    for (int k = iz-1; k <= iz+2; ++k) {
        int a = clamp ? std::clamp(i, 0, N-1) : i;
        int b = clamp ? std::clamp(j, 0, N-1) : j;
        int c = clamp ? std::clamp(k, 0, N-1) : k;

        if (a < 0 || a >= N ||
            b < 0 || b >= N ||
            c < 0 || c >= N) continue;

        double w = kernel(x-i)*kernel(y-j)*kernel(z-k);
        Vec v = sample(a,b,c,constant);

        for (int n=0; n<3; ++n)
            result[n] += w*v[n];
    }
    return result;
}

bool close(Vec a, Vec b, double tol=1e-10) {
    for (int n=0; n<3; ++n)
        if (std::abs(a[n]-b[n]) > tol) return false;
    return true;
}

int main() {
    const Vec expected{1.25, -0.8, 0.4};

    // Test all faces, edges, corners and selected exterior points.
    const double positions[] = {
        -0.5, 0, 0.5, 1.5, 5.5, 9.5, 10.5, 11, 11.5
    };

    int cases = 0;
    int failures = 0;

    for (double x : positions)
    for (double y : positions)
    for (double z : positions) {
        Vec corrected = interpolate(x,y,z,true,true);
        ++cases;

        if (!close(corrected,expected)) {
            if (++failures <= 5)
                std::cerr << "FAIL: constant field at "
                          << x << "," << y << "," << z
                          << "\n";
        }
    }

    // Clamping must leave the fully supported interior unchanged.
    for (double x : {2.25, 5.5, 8.75})
    for (double y : {2.25, 5.5, 8.75})
    for (double z : {2.25, 5.5, 8.75}) {
        ++cases;
        if (!close(
            interpolate(x,y,z,false,false),
            interpolate(x,y,z,true,false)
        )) ++failures;
    }

    // Reproduce the previously observed first-Z-boundary artifact.
    Vec original = interpolate(5,5,0.5,false,true);
    Vec corrected = interpolate(5,5,0.5,true,true);

    std::cout << "Cases tested: " << cases << "\n";
    std::cout << "Failures: " << failures << "\n";
    std::cout << "Original Bx at Z=0.5: "
              << original[0] << "\n";
    std::cout << "Clamped Bx at Z=0.5: "
              << corrected[0] << "\n";

    if (failures) return 1;
    std::cout << "PASS: boundary regression tests\n";
    return 0;
}
