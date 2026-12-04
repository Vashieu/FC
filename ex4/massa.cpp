#include <iostream>
#include <cmath>
#include <vector>
using namespace std;



int main() {
    
    const double m1 = 0.08, a1 = -0.3;
    const double m2 = 0.5, a2 = -1.3, a3 = -2.3;
    
    for(int i = 0; i < 100; i++) {
        double u = 100 * (1 - drand48());
        if(u < m1) cout << u << '\t' << pow(u, a1) << '\n';
        else if (u < m2) cout << u << '\t' << pow(u, a2) << '\n';
        else cout << u << '\t' << pow(u, a3) << '\n';
    }

    return 0;
}


/*
    const double m1 = 0.08, a1 = 0.3;
    const double m2 = 0.5, a2 = 1.3, a3 = 2.3;

    uniform_real_distribution<double> dist(0.0, 100.0);
    
    for(int i = 0; i < n; i++) {
        double u = 100.0 - dist(gen);
        if(u < m1) cluster[i].m = pow(u, a1);
        else if (u < m2) cluster[i].m = pow(u, a2);
        else cluster[i].m = pow(u, a3);
    }
*/