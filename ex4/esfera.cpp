#include <fstream>
#include <cmath>

void esfera(double R);

int main() {

    esfera(1.5);

    return 0;
}

void esfera(double R) {

    double theta, u;
    double x, y, z;
    int n = 10000;

    std::ofstream file("esfera.dat");

    for(int i = 0; i < n; i ++) {
        theta = 2 * M_PI * drand48();
        u = 2 * drand48() - 1;

        x = R * cos(theta) * sqrt(1 - u * u);
        y = R * sin(theta) * sqrt(1 - u * u);
        z = R * cbrt(drand48()) * u;
        file << x << '\t' << y << '\t' << z << '\n';
    }
    file.close();
}