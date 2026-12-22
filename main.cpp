#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <cstdlib>
using namespace std;

const int N = 50;
const double EPS = 1e-10, TOL = 1e-12;
const int MAX_STEPS = 200000;
int n;
double mu[N], lo[N], hi[N], w[N], c[N][N], x[N], rf;

// вывод ошибки и выход с кодом 1
void error(const char* msg) {
    cout << "\nОшибка: " << msg << "\n";
    exit(1);
}

// ввод числа с проверкой на мусор, NaN/Inf и границы
double chislo(double minVal, double maxVal) {
    double v;
    if (!(cin >> v) || !isfinite(v)) error("Введите число");
    if (v < minVal || v > maxVal) error("Число вне допустимого диапазона");
    return v;
}

// скалярное произведение двух векторов длины n
double proizvedenie(const double a[], const double b[]) {
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

// риск портфеля sqrt(w^T * C * w)
double risk() {
    double v = 0;
    for (int i = 0; i < n; i++) v += w[i] * proizvedenie(c[i], w);
    if (v <= 0) error("Некорректная дисперсия");
    return sqrt(v);
}

// Гаусс-Жордан для Cx = mu - rf; без перестановки строк сразу проверяем критерий Сильвестра
void gauss() {
    double a[N][N + 1];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (abs(c[i][j] - c[j][i]) > EPS) error("Матрица несимметрична");
            a[i][j] = c[i][j];
        }
        a[i][n] = mu[i] - rf;
    }
    for (int i = 0; i < n; i++) {
        double d = a[i][i];
        if (d <= TOL) error("Матрица не положительно определена или близка к вырожденной");
        for (int j = i; j <= n; j++) a[i][j] /= d;
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double f = a[k][i];
            for (int j = i; j <= n; j++) a[k][j] -= f * a[i][j];
        }
    }
    for (int i = 0; i < n; i++) x[i] = a[i][n];
}

// перекидываем вес из from в to внутри [lo, hi], минимизируя 0.5*w^T*C*w - lambda*mu^T*w
double optimize(double lambda) {
    double g[N];
    for (int i = 0; i < n; i++) g[i] = proizvedenie(c[i], w) - lambda * mu[i];
    double eps = EPS * (1.0 + abs(lambda));
    for (int step = 0; ; step++) {
        if (step == MAX_STEPS) error("Не удалось подобрать веса");
        int to = -1, from = -1;
        for (int i = 0; i < n; i++) {
            if (w[i] < hi[i] - TOL && (to < 0 || g[i] < g[to])) to = i;
            if (w[i] > lo[i] + TOL && (from < 0 || g[i] > g[from])) from = i;
        }
        if (to < 0 || from < 0 || g[from] - g[to] <= eps) return proizvedenie(w, mu);
        // оптимальный шаг переноса веса вдоль направления (from -> to)
        double d = c[to][to] + c[from][from] - 2 * c[to][from];
        double dolya = min(hi[to] - w[to], w[from] - lo[from]);
        dolya = min(dolya, (g[from] - g[to]) / d);
        w[to] += dolya;
        w[from] -= dolya;
        for (int i = 0; i < n; i++) g[i] += dolya * (c[i][to] - c[i][from]);
    }
}

// 6 точек эффективной границы подбором lambda бинарным поиском
void granica(double rMin, double rMax, double minRisk) {
    cout << setprecision(1) << "Эффективная граница (доходность / риск):\n";
    cout << rMin * 100 << "% / " << minRisk * 100 << "%\n";
    double a = 0, b = 1;
    for (int k = 1; k <= 5 && rMax - rMin > EPS; k++) {
        double target = rMin + (rMax - rMin) * k / 5;
        b = max(b, a + 1.0);
        while (b < 1e12 && optimize(b) < target - 1e-7) b *= 2;
        for (int j = 0; j < 60; j++) {
            double mid = (a + b) / 2;
            double current = optimize(mid);
            if (abs(current - target) < 1e-7) break;
            if (current < target) a = mid;
            else b = mid;
        }
        double r = proizvedenie(w, mu);
        if (abs(r - target) > 1e-4) error("Не достигнута целевая доходность");
        cout << r * 100 << "% / " << risk() * 100 << "%\n";
    }
}

int main() {
    system("chcp 65001 > nul");

    cout << "Количество активов (2-50): ";
    double count = chislo(2, N);
    n = (int)count;
    if (count != n) error("Количество должно быть целым");

    cout << "Доходности (-1..10): ";
    for (int i = 0; i < n; i++) mu[i] = chislo(-1, 10);

    cout << "Матрица ковариаций (-10..10):\n";
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) c[i][j] = chislo(-10, 10);

    cout << "Минимум и максимум каждой доли (0..1):\n";
    double left = 1, high = 0;
    for (int i = 0; i < n; i++) {
        lo[i] = chislo(0, 1);
        hi[i] = chislo(0, 1);
        if (lo[i] > hi[i]) error("Минимум больше максимума");
        left -= lo[i];
        high += hi[i];
        w[i] = lo[i];
    }
    if (left < -TOL || high < 1 - TOL) error("Невозможно набрать 100%");

    cout << "Безрисковая ставка (0..1): ";
    rf = chislo(0, 1);

    gauss();

    // жадно набираем самые доходные активы до hi[i], чтобы узнать максимум доходности rMax
    while (left > TOL) {
        int best = -1;
        for (int i = 0; i < n; i++)
            if (w[i] < hi[i] && (best < 0 || mu[i] > mu[best])) best = i;
        if (best < 0) error("Не хватает доступных долей");
        double add = min(left, hi[best] - w[best]);
        w[best] += add;
        left -= add;
    }
    double wMax[N];
    copy(w, w + n, wMax);
    double rMax = proizvedenie(w, mu);

    // портфель с минимальным риском (lambda = 0)
    double rMin = optimize(0);
    double minRisk = risk();

    // касательный портфель (максимум Шарпа с учётом rf и ограничений)
    if (rMax > rf + EPS && rMax - rMin > EPS) {
        double sum = 0;
        for (int i = 0; i < n; i++) sum += x[i];
        bool valid = (sum > EPS);
        if (valid) {
            for (int i = 0; i < n; i++) {
                x[i] /= sum;
                if (x[i] < lo[i] - TOL || x[i] > hi[i] + TOL) valid = false;
            }
        }
        if (valid) {
            copy(x, x + n, w);
        } else {
            // если аналитическое решение вышло за [lo, hi], уточняем lambda итерациями до максимума Шарпа
            copy(wMax, wMax + n, w);
            for (int it = 0; it < 20; it++) {
                double rCur = proizvedenie(w, mu);
                double sCur = risk();
                double lam = (sCur * sCur) / (rCur - rf);
                double rNext = optimize(lam);
                if (abs(rNext - rCur) < EPS) break;
            }
        }
    }

    double r = proizvedenie(w, mu), sigma = risk();
    cout << fixed << setprecision(1) << "\nОптимальные доли: ";
    for (int i = 0; i < n; i++) cout << w[i] * 100 << "% ";
    cout << "\nОжидаемая доходность: " << r * 100 << "%\n";
    cout << "Риск портфеля: " << sigma * 100 << "%\n";
    cout << "Коэффициент Шарпа: " << setprecision(2) << (r - rf) / sigma << "\n";
    granica(rMin, rMax, minRisk);
    return 0;
}
