#include <iostream>
#include <vector>
#include <random>
#include <cmath>

struct Vec3 {
    double x, y, z;
};

int main() {
    // Set velocity dispersion sigma (e.g., in km/s for stellar kinematics)
    // Note: sigma = v_p / sqrt(2)
    double vp = 1;
    double sigma = vp / M_SQRT2; 

    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<double> gauss(0.0, sigma);

    std::vector<Vec3> star_velocities(100);

    for (int i = 0; i < 100; ++i) {
        // 1. Directions are automatically isotropic (uniform on a sphere)
        // 2. Speeds sqrt(vx^2 + vy^2 + vz^2) automatically follow Maxwell-Boltzmann
        star_velocities[i] = { gauss(gen), gauss(gen), gauss(gen) };
    }

    // Example: Print first star's velocity vector and speed
    for(size_t i = 0; i < star_velocities.size(); i++) {
        double v = std::hypot(star_velocities[i].x, star_velocities[i].y, star_velocities[i].z);
        std::cout << "Star " << i + 1 << " velocity: (" 
              << star_velocities[i].x << ", " 
              << star_velocities[i].y << ", " 
              << star_velocities[i].z << ") km/s | Speed: " << v << " km/s\n";
    }
    return 0;
}
