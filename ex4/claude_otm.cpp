// N-body (Verlet) otimizado + Barnes-Hut O(N log N)
//
// Compilar:
//   g++ -O3 -march=native -fno-math-errno -fopenmp nbody_opt.cpp -o nbody
//
// Usar:
//   ./nbody 100.dat                 -> modo direto (O(N^2), vetorizado)
//   ./nbody 100.dat tree 0.5        -> Barnes-Hut com theta = 0.5
//   ./nbody bench [theta]           -> tempos direto vs arvore + erro das forcas
//
// Unidades: distancia: parsec; tempo: Myr; massa: Msol

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <random>
#include <fstream>
#include <sstream>
#include <chrono>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;

const double G    = 4.4985e-3;
const double EPS  = 0.02;
const double EPS2 = EPS * EPS;

struct coord { double x, y, z; };

// ---------- Structure of Arrays (vetoriza bem e usa melhor a cache) ----------
struct Cluster {
    vector<double> x, y, z, vx, vy, vz, m;
    size_t size() const { return x.size(); }
    void resize(size_t n) {
        x.assign(n, 0); y.assign(n, 0); z.assign(n, 0);
        vx.assign(n, 0); vy.assign(n, 0); vz.assign(n, 0); m.assign(n, 0);
    }
};
struct Acel {
    vector<double> x, y, z;
    void resize(size_t n) { x.assign(n, 0); y.assign(n, 0); z.assign(n, 0); }
};

// =====================================================================
//  Forca direta O(N^2)
//  - sem ramos: o termo i==j da dx=dy=dz=0 e softening>0 -> contribuicao nula
//  - ciclo interno vetorizado (SIMD), ciclo externo paralelo se N for grande
// =====================================================================
void accel_direto(const Cluster& c, Acel& a) {
    const int N = (int)c.size();
    const double *x = c.x.data(), *y = c.y.data(), *z = c.z.data(), *m = c.m.data();

    #pragma omp parallel for schedule(static) if(N >= 2000)
    for (int i = 0; i < N; i++) {
        const double xi = x[i], yi = y[i], zi = z[i];
        double ax = 0, ay = 0, az = 0;
        #pragma omp simd reduction(+:ax,ay,az)
        for (int j = 0; j < N; j++) {
            const double dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
            const double d2 = dx*dx + dy*dy + dz*dz + EPS2;
            const double f  = G * m[j] / (d2 * sqrt(d2));
            ax += f * dx; ay += f * dy; az += f * dz;
        }
        a.x[i] = ax; a.y[i] = ay; a.z[i] = az;
    }
}

// =====================================================================
//  Barnes-Hut: octree com monopolo (massa total no centro de massa)
//  Custo por passo: O(N log N)
// =====================================================================
struct No {
    double x, y, z, m;     // centro de massa e massa
    double size2;          // (lado do cubo)^2
    int filho[8];          // indices dos filhos (-1 = vazio)
    int b, e;              // intervalo [b,e) no vetor ordenado
    bool folha;
};

class Arvore {
public:
    void construir(const Cluster& c) {
        const int N = (int)c.size();
        idx.resize(N); iota(idx.begin(), idx.end(), 0);
        tmp.resize(N);
        nos.clear(); nos.reserve(2 * N + 16);

        double xmin = c.x[0], xmax = xmin, ymin = c.y[0], ymax = ymin, zmin = c.z[0], zmax = zmin;
        for (int i = 1; i < N; i++) {
            xmin = min(xmin, c.x[i]); xmax = max(xmax, c.x[i]);
            ymin = min(ymin, c.y[i]); ymax = max(ymax, c.y[i]);
            zmin = min(zmin, c.z[i]); zmax = max(zmax, c.z[i]);
        }
        const double h = 0.5 * max({xmax - xmin, ymax - ymin, zmax - zmin}) * 1.000001 + 1e-12;
        build(c, 0, N, 0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax), h, 0);

        // copias ordenadas pela arvore -> folhas contiguas em memoria
        sx.resize(N); sy.resize(N); sz.resize(N); sm.resize(N);
        for (int k = 0; k < N; k++) {
            sx[k] = c.x[idx[k]]; sy[k] = c.y[idx[k]]; sz[k] = c.z[idx[k]]; sm[k] = c.m[idx[k]];
        }
    }

    void acel(const Cluster& c, double theta, Acel& a) const {
        const int N = (int)c.size();
        const double theta2 = theta * theta;

        #pragma omp parallel for schedule(dynamic, 16) if(N >= 2000)
        for (int k = 0; k < N; k++) {
            const double xi = sx[k], yi = sy[k], zi = sz[k];
            double ax = 0, ay = 0, az = 0;
            int pilha[512]; int sp = 0;
            pilha[sp++] = 0;

            while (sp) {
                const No& nd = nos[pilha[--sp]];
                if (nd.folha) {
                    for (int j = nd.b; j < nd.e; j++) {          // soma direta (j==i da 0)
                        const double dx = sx[j] - xi, dy = sy[j] - yi, dz = sz[j] - zi;
                        const double d2 = dx*dx + dy*dy + dz*dz + EPS2;
                        const double f  = G * sm[j] / (d2 * sqrt(d2));
                        ax += f * dx; ay += f * dy; az += f * dz;
                    }
                } else {
                    const double dx = nd.x - xi, dy = nd.y - yi, dz = nd.z - zi;
                    const double d2 = dx*dx + dy*dy + dz*dz;
                    if (nd.size2 < theta2 * d2) {                // no suficientemente longe: monopolo
                        const double d2e = d2 + EPS2;
                        const double f = G * nd.m / (d2e * sqrt(d2e));
                        ax += f * dx; ay += f * dy; az += f * dz;
                    } else {                                      // abrir o no
                        for (int o = 0; o < 8; o++)
                            if (nd.filho[o] >= 0) pilha[sp++] = nd.filho[o];
                    }
                }
            }
            const int i = idx[k];
            a.x[i] = ax; a.y[i] = ay; a.z[i] = az;
        }
    }

private:
    static constexpr int FOLHA = 8;   // max. estrelas por folha
    static constexpr int MAXD  = 40;  // profundidade maxima (protege contra pontos coincidentes)
    vector<No> nos;
    vector<int> idx, tmp;
    vector<double> sx, sy, sz, sm;

    int build(const Cluster& c, int b, int e, double cx, double cy, double cz, double h, int depth) {
        const int id = (int)nos.size();
        nos.emplace_back();
        No nd;
        nd.size2 = 4 * h * h; nd.b = b; nd.e = e;
        for (int o = 0; o < 8; o++) nd.filho[o] = -1;

        if (e - b <= FOLHA || depth >= MAXD) {
            nd.folha = true;
            double M = 0, X = 0, Y = 0, Z = 0;
            for (int k = b; k < e; k++) {
                const int i = idx[k];
                M += c.m[i]; X += c.m[i] * c.x[i]; Y += c.m[i] * c.y[i]; Z += c.m[i] * c.z[i];
            }
            nd.m = M; nd.x = X / M; nd.y = Y / M; nd.z = Z / M;
            nos[id] = nd;
            return id;
        }
        nd.folha = false;

        // ordenar indices por octante (counting sort)
        auto oct = [&](int i) {
            return (c.x[i] > cx) | ((c.y[i] > cy) << 1) | ((c.z[i] > cz) << 2);
        };
        int cnt[9] = {0};
        for (int k = b; k < e; k++) cnt[oct(idx[k]) + 1]++;
        for (int o = 0; o < 8; o++) cnt[o + 1] += cnt[o];
        int pos[8];
        for (int o = 0; o < 8; o++) pos[o] = cnt[o];
        for (int k = b; k < e; k++) { const int o = oct(idx[k]); tmp[b + pos[o]++] = idx[k]; }
        copy(tmp.begin() + b, tmp.begin() + e, idx.begin() + b);

        double M = 0, X = 0, Y = 0, Z = 0;
        const double hh = 0.5 * h;
        for (int o = 0; o < 8; o++) {
            if (cnt[o + 1] == cnt[o]) continue;
            const int ch = build(c, b + cnt[o], b + cnt[o + 1],
                                 cx + ((o & 1) ? hh : -hh),
                                 cy + ((o & 2) ? hh : -hh),
                                 cz + ((o & 4) ? hh : -hh), hh, depth + 1);
            nd.filho[o] = ch;
            const No& n = nos[ch];
            M += n.m; X += n.m * n.x; Y += n.m * n.y; Z += n.m * n.z;
        }
        nd.m = M; nd.x = X / M; nd.y = Y / M; nd.z = Z / M;
        nos[id] = nd;
        return id;
    }
};

// ---------- escolha do metodo de forca ----------
enum Modo { DIRETO, ARVORE };

struct Integrador {
    Modo modo = DIRETO;
    double theta = 0.5;
    Arvore arv;
    void acel(const Cluster& c, Acel& a) {
        if (modo == DIRETO) accel_direto(c, a);
        else { arv.construir(c); arv.acel(c, theta, a); }
    }
};

// =====================================================================
//  Velocity-Verlet (mesmo esquema do codigo original)
// =====================================================================
struct Resultado {
    double media = 0, desvpad = 0;
    vector<int> N;
};

Resultado verlet(int n_fotos, double dt, double rt, Cluster& c, Integrador& I) {
    const size_t n = c.size();
    Acel a; a.resize(n);
    I.acel(c, a);

    double M = 0;
    for (size_t i = 0; i < n; i++) M += c.m[i];

    Resultado res;
    res.N.reserve(n_fotos);
    double soma = 0, soma2 = 0;
    const double hdt = 0.5 * dt, hdt2 = 0.5 * dt * dt, rt2 = rt * rt;

    for (int passo = 0; passo < n_fotos; passo++) {
        double X = 0, Y = 0, Z = 0;
        for (size_t i = 0; i < n; i++) { X += c.x[i] * c.m[i]; Y += c.y[i] * c.m[i]; Z += c.z[i] * c.m[i]; }
        X /= M; Y /= M; Z /= M;

        int cont = 0;
        for (size_t i = 0; i < n; i++) {
            const double dx = c.x[i] - X, dy = c.y[i] - Y, dz = c.z[i] - Z;
            cont += (dx*dx + dy*dy + dz*dz < rt2);
        }
        res.N.push_back(cont);
        soma += cont * dt; soma2 += (double)cont * cont * dt;

        for (size_t i = 0; i < n; i++) {
            c.x[i] += dt * c.vx[i] + hdt2 * a.x[i];
            c.y[i] += dt * c.vy[i] + hdt2 * a.y[i];
            c.z[i] += dt * c.vz[i] + hdt2 * a.z[i];
            c.vx[i] += hdt * a.x[i]; c.vy[i] += hdt * a.y[i]; c.vz[i] += hdt * a.z[i];
        }
        I.acel(c, a);
        for (size_t i = 0; i < n; i++) {
            c.vx[i] += hdt * a.x[i]; c.vy[i] += hdt * a.y[i]; c.vz[i] += hdt * a.z[i];
        }
    }
    res.media = soma / (n_fotos * dt);
    const double n2 = soma2 / (n_fotos * dt);
    res.desvpad = max(0.0, sqrt(max(0.0, n2 - res.media * res.media)));
    return res;
}

// =====================================================================
//  Condicoes iniciais (igual ao original, em SoA)
// =====================================================================
Cluster inicializacao_cluster(int n, double vp, mt19937& gen) {
    Cluster cl; cl.resize(n);

    const double c1 = 1.785378, p1 = 0.435306, p2 = 0.864872;
    uniform_real_distribution<double> fm(0, 1);

    for (int i = 0; i < n; i++) {
        double u = fm(gen);
        if (u < p1)      cl.m[i] = pow((0.7 / c1) * u, 1.0 / 0.7);
        else if (u < p2) cl.m[i] = pow(pow(0.08, -0.3) - (0.3 / (0.08 * c1) * (u - p1)), -1.0 / 0.3);
        else             cl.m[i] = pow(pow(0.5, -1.3) - (1.3 / (0.04 * c1) * (u - p2)), -1.0 / 1.3);
    }

    const double rc = 1.0, rt = 5.0;
    const double inv_rt = 1.0 / sqrt(1.0 + (rt / rc) * (rt / rc));
    auto radial_pdf = [&](double r) -> double {
        if (r < 0.0 || r >= rt) return 0.0;
        return r * r * (1.0 / sqrt(1.0 + (r / rc) * (r / rc)) - inv_rt);
    };
    double p_max = 0.0;
    const int range = 10000;
    for (int i = 0; i <= range; i++) p_max = max(p_max, radial_pdf(rt * i / range));

    uniform_real_distribution<double> dist_r(0.0, rt), dist_y(0.0, p_max);
    for (int i = 0; i < n; i++) {
        double re;
        do { re = dist_r(gen); } while (dist_y(gen) > radial_pdf(re));
        const double theta = 2 * M_PI * fm(gen), u = 2 * fm(gen) - 1, s = sqrt(1 - u * u);
        cl.x[i] = re * cos(theta) * s; cl.y[i] = re * sin(theta) * s; cl.z[i] = re * u;
    }

    normal_distribution<double> gauss(0.0, vp / M_SQRT2);
    for (int i = 0; i < n; i++) { cl.vx[i] = gauss(gen); cl.vy[i] = gauss(gen); cl.vz[i] = gauss(gen); }
    return cl;
}

coord accel_2corpos(coord r, double GM) {
    double d = sqrt(r.x * r.x + r.y * r.y);
    double f = -GM / (d * d * d);
    return { f * r.x, f * r.y, 0 };
}

// =====================================================================
//  Benchmark: tempo e erro (direto vs arvore)
// =====================================================================
void benchmark(double theta) {
    using clk = chrono::steady_clock;
    mt19937 gen(12345);
    cout << "theta = " << theta << "\n"
         << setw(8) << "N" << setw(14) << "direto [ms]" << setw(14) << "arvore [ms]"
         << setw(12) << "speedup" << setw(16) << "erro rel. med." << setw(16) << "erro rel. max" << "\n";

    for (int N : {500, 1000, 2000, 4000, 8000, 16000, 32000, 64000}) {
        Cluster c = inicializacao_cluster(N, 1.0227, gen);
        Acel ad, at; ad.resize(N); at.resize(N);
        Arvore arv;

        auto t0 = clk::now();
        accel_direto(c, ad);
        auto t1 = clk::now();
        arv.construir(c); arv.acel(c, theta, at);
        auto t2 = clk::now();

        double emed = 0, emax = 0;
        for (int i = 0; i < N; i++) {
            const double dx = at.x[i] - ad.x[i], dy = at.y[i] - ad.y[i], dz = at.z[i] - ad.z[i];
            const double ref = sqrt(ad.x[i]*ad.x[i] + ad.y[i]*ad.y[i] + ad.z[i]*ad.z[i]);
            const double err = sqrt(dx*dx + dy*dy + dz*dz) / ref;
            emed += err; emax = max(emax, err);
        }
        emed /= N;
        const double td = chrono::duration<double, milli>(t1 - t0).count();
        const double tt = chrono::duration<double, milli>(t2 - t1).count();
        cout << setw(8) << N << setw(14) << fixed << setprecision(2) << td << setw(14) << tt
             << setw(12) << td / tt << setw(16) << scientific << setprecision(2) << emed
             << setw(16) << emax << fixed << "\n";
    }
}

// =====================================================================
int main(int argc, char* argv[]) {
    if (argc < 2) {
        cout << "usar: " << argv[0] << " 10.dat|100.dat|500.dat [direct|tree] [theta]\n"
             << "      " << argv[0] << " bench [theta]\n";
        return 1;
    }
    string dados = argv[1];

    if (dados == "bench") { benchmark(argc > 2 ? atof(argv[2]) : 0.5); return 0; }

    Modo modo = DIRETO;
    double theta = 0.5;
    if (argc > 2 && string(argv[2]) == "tree") modo = ARVORE;
    if (argc > 3) theta = atof(argv[3]);

    random_device rd;

    // ---------------- Exercicio 4.1 (O(n_fotos), nao precisa de otimizacao pesada) ----------------
    int n_fotos = 10000;
    double periodo = 5 * 90.31;
    double dt = periodo / n_fotos;
    double GM = 2 * G;

    coord r0 = {2, 0, 0};
    coord v0 = {0, 2 * 0.02045, 0};
    coord a0 = accel_2corpos(r0, GM);
    coord r1 = {r0.x + v0.x * dt + 0.5 * a0.x * dt * dt, r0.y + v0.y * dt + 0.5 * a0.y * dt * dt, 0};

    vector<coord> posicao;
    posicao.reserve(n_fotos);
    posicao.push_back(r0);
    posicao.push_back(r1);
    for (int i = 1; i < n_fotos - 1; i++) {
        coord a = accel_2corpos(posicao[i], GM);
        posicao.push_back({2 * posicao[i].x - posicao[i - 1].x + a.x * dt * dt,
                           2 * posicao[i].y - posicao[i - 1].y + a.y * dt * dt, 0});
    }
    {
        ofstream file("Energia.dat");
        coord v = v0;
        for (size_t i = 0; i < posicao.size(); i++) {
            double t = i * dt;
            double dist = sqrt(posicao[i].x * posicao[i].x + posicao[i].y * posicao[i].y);
            double V = -1.901e36 * G / dist;
            double T = 1.901e36 * 0.25 * (v.x * v.x + v.y * v.y);
            double E = T + V;
            file << t << '\t' << dist << '\t' << V << '\n'
                 << t << '\t' << dist << '\t' << T << '\n'
                 << t << '\t' << dist << '\t' << E << '\n';
            if (i < posicao.size() - 2)
                v = {(posicao[i + 2].x - posicao[i].x) / (2 * dt),
                     (posicao[i + 2].y - posicao[i].y) / (2 * dt), 0};
        }
    }

    // ---------------- Exercicio 4.2 ----------------
    n_fotos = 1000;
    periodo = 10.0;
    dt = periodo / n_fotos;
    const double rt = 2;

    Cluster aglo;
    {
        ifstream file1(dados);
        string linha;
        double x, y, z, vx, vy, vz, m;
        vector<double> *v[7] = {&aglo.x, &aglo.y, &aglo.z, &aglo.vx, &aglo.vy, &aglo.vz, &aglo.m};
        while (getline(file1, linha)) {
            istringstream iss(linha);
            if (iss >> x >> y >> z >> vx >> vy >> vz >> m) {
                const double val[7] = {x, y, z, vx * 1e6, vy * 1e6, vz * 1e6, m};  // pc/yr -> pc/Myr
                for (int k = 0; k < 7; k++) v[k]->push_back(val[k]);
            }
        }
    }

    cout << "Valor esperado e desvios para o problema 4.2" << '\n';
    {
        Integrador I; I.modo = modo; I.theta = theta;
        Resultado r = verlet(n_fotos, dt, rt, aglo, I);
        ofstream file2("distribuicao_" + dados);
        for (int p = 0; p < n_fotos; p++) file2 << dt * p << '\t' << r.N[p] << '\n';
        cout << "E[n]\t" << r.media << "\tDesv.Pad:\t" << r.desvpad << '\n';
    }
    cout << "---------------" << '\n' << "Problema 4.3" << '\n';

    // ---------------- Exercicio 4.3: 10 realizacoes independentes -> em paralelo ----------------
    const double vp = 1.0227, rt1 = 5.0;
    const int NREAL = 10;
    vector<unsigned> seeds(NREAL);
    for (auto& s : seeds) s = rd();
    vector<Resultado> res(NREAL);

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < NREAL; i++) {
        mt19937 gen(seeds[i]);
        Cluster sistema = inicializacao_cluster(100, vp, gen);
        Integrador I; I.modo = modo; I.theta = theta;
        res[i] = verlet(n_fotos, dt, rt1, sistema, I);
    }
    for (int i = 0; i < NREAL; i++) {
        ofstream file("dist_random" + to_string(i + 1) + ".dat");
        for (int p = 0; p < n_fotos; p++) file << dt * p << '\t' << res[i].N[p] << '\n';
        cout << "E[n]\t" << res[i].media << "\tDesv.Pad:\t" << res[i].desvpad << '\n';
    }
    return 0;
}