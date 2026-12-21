#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <algorithm>
using namespace std;

const int MAX = 50;
int n;
double mu[MAX], lo[MAX], hi[MAX], w[MAX], cov[MAX][MAX], inv[MAX][MAX], rf;

void oshibka(const char* s) {
    cout << "\nОшибка: " << s << "\n";
    exit(0);
}

double chislo(double a, double b) {
    double x;
    if (!(cin >> x)) oshibka("введено не число");
    if (x < a || x > b) oshibka("число вне допустимого диапазона");
    return x;
}

bool obratnaya() {
    double a[MAX][MAX];
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            a[i][j] = cov[i][j];
            inv[i][j] = (i == j);
        }
    for (int i = 0; i < n; i++) {
        int p = i;
        for (int k = i + 1; k < n; k++)
            if (fabs(a[k][i]) > fabs(a[p][i])) p = k;
        if (fabs(a[p][i]) < 1e-9) return false;
        for (int j = 0; j < n; j++) {
            swap(a[i][j], a[p][j]);
            swap(inv[i][j], inv[p][j]);
        }
        double d = a[i][i];
        for (int j = 0; j < n; j++) {
            a[i][j] /= d;
            inv[i][j] /= d;
        }
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double f = a[k][i];
            for (int j = 0; j < n; j++) {
                a[k][j] -= f * a[i][j];
                inv[k][j] -= f * inv[i][j];
            }
        }
    }
    return true;
}

int main() {
    system("chcp 65001 > nul");

    cout << "Количество активов (2-50): ";
    double t = chislo(2, 50);
    if (t != (int)t) oshibka("количество активов должно быть целым");
    n = (int)t;

    cout << "Ожидаемые доходности (от -1 до 10): ";
    for (int i = 0; i < n; i++) mu[i] = chislo(-1, 10);

    cout << "Матрица ковариаций " << n << "x" << n << " (от -10 до 10):\n";
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) cov[i][j] = chislo(-10, 10);

    cout << "Ограничения min max для каждого актива (от 0 до 1):\n";
    double sMin = 0, sMax = 0;
    for (int i = 0; i < n; i++) {
        lo[i] = chislo(0, 1);
        hi[i] = chislo(0, 1);
        if (lo[i] > hi[i]) oshibka("min не может быть больше max");
        sMin += lo[i];
        sMax += hi[i];
    }
    if (sMin > 1 + 1e-9 || sMax < 1 - 1e-9) oshibka("при таких ограничениях сумма долей не может быть 100%");

    cout << "Безрисковая ставка (от 0 до 1): ";
    rf = chislo(0, 1);

    for (int i = 0; i < n; i++) {
        if (cov[i][i] <= 0) oshibka("дисперсии на диагонали должны быть больше 0");
        for (int j = 0; j < n; j++) {
            if (fabs(cov[i][j] - cov[j][i]) > 1e-9) oshibka("матрица ковариаций должна быть симметричной");
            if (cov[i][j] * cov[i][j] > cov[i][i] * cov[j][j] + 1e-12) oshibka("корреляция активов больше 1");
        }
    }
    if (!obratnaya()) oshibka("матрица ковариаций вырождена");

    double s = 0, s2 = 0;
    for (int i = 0; i < n; i++) {
        w[i] = 0;
        for (int j = 0; j < n; j++) w[i] += inv[i][j] * mu[j];
        s += w[i];
    }
    if (fabs(s) < 1e-9) oshibka("не удалось нормировать доли");
    for (int i = 0; i < n; i++) {
        w[i] = min(hi[i], max(lo[i], w[i] / s));
        s2 += w[i];
    }
    if (s2 < 1e-9) oshibka("не удалось нормировать доли");
    for (int i = 0; i < n; i++) w[i] /= s2;

    double r = 0, disp = 0;
    for (int i = 0; i < n; i++) {
        r += w[i] * mu[i];
        for (int j = 0; j < n; j++) disp += w[i] * w[j] * cov[i][j];
    }
    if (disp <= 1e-12) oshibka("некорректная матрица ковариаций (риск портфеля <= 0)");
    double risk = sqrt(disp);

    cout << fixed << setprecision(1) << "\nОптимальные доли: ";
    for (int i = 0; i < n; i++) cout << w[i] * 100 << "% ";
    cout << "\nОжидаемая доходность: " << r * 100 << "%\n";
    cout << "Риск портфеля: " << risk * 100 << "%\n";
    cout << "Коэффициент Шарпа: " << setprecision(2) << (r - rf) / risk << "\n";

    double A = 0, B = 0, C = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            A += inv[i][j];
            B += inv[i][j] * mu[j];
            C += mu[i] * inv[i][j] * mu[j];
        }
    double D = A * C - B * B;
    if (D > 1e-12 && A > 0) {
        double rMin = B / A, rMax = mu[0];
        for (int i = 1; i < n; i++) rMax = max(rMax, mu[i]);
        cout << setprecision(1) << "\nЭффективная граница (доходность / риск):\n";
        for (int k = 0; k <= 5; k++) {
            double x = rMin + (rMax - rMin) * k / 5;
            double v = (A * x * x - 2 * B * x + C) / D;
            cout << x * 100 << "% / " << sqrt(max(v, 0.0)) * 100 << "%\n";
        }
    }
    return 0;
}
