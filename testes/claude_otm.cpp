#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <random>
#include <fstream>
#include <sstream>
#include <string>
using namespace std;

// Unidades usadas para o codigo - distancia: parsec; tempo: Milhao anos; massa: Massa_Solar; Energia: Joule

const double G = 4.4985e-3;

struct coord{
    double x;
    double y;
    double z;
};

struct estrela{
    coord r;
    coord v;
    double m;
};

coord accel_2corpos( coord r, double GM);
void accel_all(const vector<estrela>& s, vector<coord>& a);
int contagem_cm(const vector<estrela>& e, double M, double rt);
vector<estrela> inicializacao_cluster(int n, double vp, mt19937& gen);
void verlet(int n_fotos, double dt, double rt, vector<estrela>& aglomerado, vector<coord>& a, ofstream &file);

int main(int argc, char *argv[]) {

    if(argc < 2) { cout << "usar:" << '\t' << argv[0] << "10.dat || 100.dat || 500.dat" << endl; return 1; }

    string dados = argv[1];

    // setup para os numeros aleatorios

    random_device rd;
    mt19937 gen(rd());

    int n_fotos = 10000;
    double periodo =  5 * 90.31;
    double dt = periodo / n_fotos;
    double GM = 2 * G;

    // Exercicio 4.1

    // Condicoes iniciais
    coord r0 = {2, 0, 0};
    coord v0 = {0, 2 * 0.02045, 0};
    coord a0 = accel_2corpos(r0, GM);
    coord r1 = {r0.x + v0.x * dt + 0.5 * a0.x * dt * dt, r0.y + v0.y * dt + 0.5 * a0.y * dt * dt, 0};

    vector<coord> posicao;
    posicao.reserve(n_fotos);
    posicao.push_back(r0);
    posicao.push_back(r1);


    for(int i = 1; i < n_fotos - 1; i++) {
        coord a = accel_2corpos(posicao[i], GM);
        coord r_atual = {2 * posicao[i].x - posicao[i - 1].x + a.x * dt * dt, 2 * posicao[i].y - posicao[i - 1].y + a.y * dt * dt, 0};
        posicao.push_back(r_atual);
    }

    ofstream file("Energia.dat");

    coord v = v0;
    for(size_t i = 0; i < posicao.size(); i++) {

        double t = i * dt;
        double dist = sqrt(posicao[i].x * posicao[i].x + posicao[i].y * posicao[i].y);

        double V = - 1.901e36 * G / dist;
        double T = 1.901e36 * 0.25 * (v.x * v.x + v.y * v.y);
        double E = T + V;

        file << t << '\t' << dist << '\t'<< V << '\n'
         << t << '\t' << dist << '\t' << T << '\n'
         << t << '\t' << dist << '\t' << E << '\n';

        if(i < posicao.size() - 2)
        v = {(posicao[i + 2].x - posicao[i].x)/(2*dt), (posicao[i + 2].y - posicao[i].y)/(2*dt), 0};
        //v_(i+1) = x_(i + 2) - x_(i) / 2dt
    }
    file.close();


    // Exercicio 4.2

    n_fotos = 1000;
    periodo =  10.0;
    dt = periodo / n_fotos;
    const double rt = 2; // psc

    vector<estrela> aglomerado;

    ifstream file1(dados);
    string aux;
    estrela e;

    while(getline(file1, aux)) {
        istringstream iss(aux);

        if (iss >> e.r.x >> e.r.y >> e.r.z >> e.v.x >> e.v.y >> e.v.z >> e.m) {
            e.v.x *= 1e6;  e.v.y *= 1e6;  e.v.z *= 1e6;   // pc/yr -> pc/Myr
            aglomerado.push_back(e);
        }
    }


    vector<coord> a(aglomerado.size());
    accel_all(aglomerado, a);

    // Evolucao do sistema

    string dist {"distribuicao_"};

    ofstream file2(dist + argv[1]);

    cout << "Valor esperado e desvios para o problema 4.2" << '\n';

    verlet(n_fotos, dt, rt, aglomerado, a, file2);

    file2.close();

    cout << "---------------" << '\n';

    cout << "Problema 4.3" << '\n';

    // Exercicio 4.3

    double vp = 1.0227; // psc /Myear
    double rt1 = 5.0;

    for (int run = 1; run <= 10; run++) {

        vector<estrela> sistema = inicializacao_cluster(100, vp, gen);
        vector<coord> a1(sistema.size());
        accel_all(sistema, a1);

        string nome {"dist_random"};
        string extensao {".dat"};
        nome += to_string(run) + extensao;

        ofstream out(nome);

        verlet(n_fotos, dt, rt1, sistema, a1, out);

        out.close();
    }

    return 0;
}

// Aceleracoes de todas as particulas, cada par calculado uma so vez (3a lei de Newton)
void accel_all(const vector<estrela>& s, vector<coord>& a) {
    const size_t N = s.size();
    fill(a.begin(), a.end(), coord{0.0, 0.0, 0.0});

    for (size_t i = 0; i < N; i++) {
        const double xi = s[i].r.x, yi = s[i].r.y, zi = s[i].r.z;
        const double Gmi = G * s[i].m;
        double ax = 0.0, ay = 0.0, az = 0.0;

        for (size_t j = i + 1; j < N; j++) {
            const double dx = s[j].r.x - xi;
            const double dy = s[j].r.y - yi;
            const double dz = s[j].r.z - zi;
            const double d2 = dx*dx + dy*dy + dz*dz;
            const double inv = 1.0 / (d2 * sqrt(d2));

            const double fi = G * s[j].m * inv;   // efeito de j em i
            const double fj = Gmi * inv;          // efeito de i em j

            ax += fi * dx;  ay += fi * dy;  az += fi * dz;
            a[j].x -= fj * dx;  a[j].y -= fj * dy;  a[j].z -= fj * dz;
        }
        a[i].x += ax;  a[i].y += ay;  a[i].z += az;
    }
}

// Centro de massa + contagem de estrelas a menos de rt (sem sqrt)
int contagem_cm(const vector<estrela>& e, double M, double rt) {
    double cx = 0, cy = 0, cz = 0;
    for (const auto& p : e) { cx += p.r.x * p.m; cy += p.r.y * p.m; cz += p.r.z * p.m; }
    cx /= M;  cy /= M;  cz /= M;

    const double rt2 = rt * rt;
    int soma = 0;
    for (const auto& p : e) {
        const double dx = p.r.x - cx, dy = p.r.y - cy, dz = p.r.z - cz;
        soma += (dx*dx + dy*dy + dz*dz < rt2);
    }
    return soma;
}

void verlet(int n_fotos, double dt, double rt, vector<estrela>& s, vector<coord>& a, ofstream &file) {

    double M = 0;
    for (const auto& p : s) M += p.m;

    const double hdt = 0.5 * dt, hdt2 = 0.5 * dt * dt;
    double sum_n = 0, sum_n2 = 0;

    for (int passo = 0; passo < n_fotos; passo++) {

        const int N = contagem_cm(s, M, rt);

        sum_n  += N * dt;
        sum_n2 += (double) N * N * dt;

        file << dt * passo << '\t' << N << '\n';

        // atualizacao da posicao e meio-passo da velocidade
        for (size_t i = 0; i < s.size(); i++) {
            s[i].r.x += dt * s[i].v.x + hdt2 * a[i].x;
            s[i].r.y += dt * s[i].v.y + hdt2 * a[i].y;
            s[i].r.z += dt * s[i].v.z + hdt2 * a[i].z;

            s[i].v.x += hdt * a[i].x;
            s[i].v.y += hdt * a[i].y;
            s[i].v.z += hdt * a[i].z;
        }

        accel_all(s, a);

        // segundo meio-passo da velocidade
        for (size_t i = 0; i < s.size(); i++) {
            s[i].v.x += hdt * a[i].x;
            s[i].v.y += hdt * a[i].y;
            s[i].v.z += hdt * a[i].z;
        }
    }

    const double T = n_fotos * dt;
    const double expected_n = sum_n / T;
    const double n_2 = sum_n2 / T;
    const double desvpad = max(0.0, sqrt(max(0.0, n_2 - expected_n * expected_n)));

    cout << "E[n]" << '\t' << expected_n << '\t' <<  "Desv.Pad:" << '\t' << desvpad << '\n';
}

vector<estrela> inicializacao_cluster(int n, double vp, mt19937& gen) {

    vector<estrela> cluster(n);

    // configuracao da massa
    const double c1 = 1.785378;
    const double p1 = 0.435306;
    const double p2 = 0.864872;

    uniform_real_distribution<double> fm(0,1);

    for(int i = 0; i < n; i++) {
        double u = fm(gen);

        if(u < p1) cluster[i].m = pow((0.7 / c1) * u, (double) 1 / 0.7);
        else if (u < p2) cluster[i].m = pow(pow(0.08, -0.3) - (0.3/(0.08 * c1) * (u - p1)), - (double) 1 / 0.3);
        else cluster[i].m = pow(pow(0.5, -1.3) - (1.3/(0.04 * c1) * (u - p2)), - (double) 1 / 1.3);
    }

    // ------------------------

    // configuracao das posicoes

    double rc = 1.0, rt = 5.0;

    double inv_rt = (double) 1 / sqrt(1.0 + (rt / rc) * (rt / rc));

    auto radial_pdf = [&](double r) -> double {
        if (r < 0.0 || r >= rt) return 0.0;
        double n_r = ((double) 1 / sqrt(1.0 + (r / rc) * (r / rc))) - inv_rt;
        return r * r * n_r;
    };

    double p_max = 0.0;
    const int range = 10000;
    for (int i = 0; i <= range; i++) {
        double r_test = (rt * i) / range;
        p_max = max(p_max, radial_pdf(r_test));
    }

    uniform_real_distribution<double> dist_r(0.0, rt);
    uniform_real_distribution<double> dist_y(0.0, p_max);

    for(int i = 0; i < n; i++) {

        double re;
        do {
            re = dist_r(gen);
        } while (dist_y(gen) > radial_pdf(re));

        double theta = 2 * M_PI * fm(gen);
        double u = 2 * fm(gen) - 1;

        cluster[i].r.x = re * cos(theta) * sqrt(1 - u * u);
        cluster[i].r.y = re * sin(theta) * sqrt(1 - u * u);
        cluster[i].r.z = re * u;
    }

    // ------------------------

    //configuracao das velocidades

    double sigma = vp / M_SQRT2;

    normal_distribution<double> gauss(0.0, sigma);

    for (int i = 0; i < n; i++) {
        cluster[i].v = { gauss(gen), gauss(gen), gauss(gen) };
    }

    return cluster;
}

coord accel_2corpos( coord r, double GM) {
    double d = sqrt(r.x * r.x + r.y * r.y);
    double f = -GM / (d * d * d);
    return { f * r.x, f * r.y };
}