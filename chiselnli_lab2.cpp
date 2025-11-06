#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <windows.h>

using namespace std;

const int N = 2;
const double t0 = 0.0;
const double T = 5.0;
const double eps = 1e-2;
const double epsM = 1e-6;
const double tau0 = 0.05;
const int p = 4;
const double HMIN = 1e-8;
const double HMAX = 0.2;

// Система ЗДР
vector<double> F(double t, const vector<double>& y) {
    vector<double> dy(N);
    dy[0] = sqrt(t * t + y[0] * y[0]) + y[1];
    dy[1] = cos(2.0 * y[1]) + y[0];
    return dy;
}

// Крок Рунге–Кутта 4-го порядку
vector<double> RK4Step(double t, const vector<double>& y, double h) {
    vector<double> k1 = F(t, y);
    vector<double> y_temp(N);

    for (int i = 0; i < N; i++)
        y_temp[i] = y[i] + 0.5 * h * k1[i];
    vector<double> k2 = F(t + h / 2.0, y_temp);

    for (int i = 0; i < N; i++)
        y_temp[i] = y[i] + 0.5 * h * k2[i];
    vector<double> k3 = F(t + h / 2.0, y_temp);

    for (int i = 0; i < N; i++)
        y_temp[i] = y[i] + h * k3[i];
    vector<double> k4 = F(t + h, y_temp);

    vector<double> y_next(N);
    for (int i = 0; i < N; i++)
        y_next[i] = y[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);

    return y_next;
}

int main() {
    SetConsoleOutputCP(1251);
    cout << fixed << setprecision(8);

    double t = t0;
    double tau = tau0;
    vector<double> y = { 0.5, 1.0 };
    int step = 0;
    double emax = 0.0;

    cout << "step\t t\t\t y1\t\t y2\t\t похибка E\t\t крок τ\n";

    cout << step << "\t" << t << "\t" << y[0] << "\t" << y[1] << "\t" << 0.0 << "\t" << tau << "\n";

    while (fabs(T - t) > epsM) {
        if (t + tau > T)
            tau = T - t;

        vector<double> w = RK4Step(t, y, tau);

        vector<double> y_half = RK4Step(t, y, tau / 2.0);
        y_half = RK4Step(t + tau / 2.0, y_half, tau / 2.0);

        double E = 0.0;
        for (int i = 0; i < N; i++) {
            double denom = max(1.0, fabs(y[i]));
            double localErr = fabs(y_half[i] - w[i]) / ((pow(2.0, p) - 1.0) * denom);
            E = max(E, localErr);
        }
        if (E == 0.0) E = eps / 10.0;

        double S = pow(eps / E, 1.0 / (p + 1.0));
        double tau_new = tau * min(5.0, max(0.1, 0.9 * S));
        tau_new = max(HMIN, min(HMAX, tau_new));

        if (E <= eps) {
            t += tau;
            for (int i = 0; i < N; i++)
                y[i] = y_half[i] + (y_half[i] - w[i]) / (pow(2.0, p) - 1.0);

            emax = max(emax, E);
            step++;

            cout << step << "\t" << t << "\t" << y[0] << "\t" << y[1]
                << "\t" << E << "\t" << tau << "\n";
        }
        else {
            tau = tau_new;
            continue;
        }

        tau = tau_new;

        if (tau < HMIN) {
            cout << "⚠️  Крок занадто малий — інтегрування зупинено.\n";
            break;
        }
    }

    cout << "---------------------------------------------------------------\n";
    cout << "Кількість кроків: " << step << "\n";
    cout << "Максимальна похибка Emax = " << emax << "\n";

    return 0;
}
