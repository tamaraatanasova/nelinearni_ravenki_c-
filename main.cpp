#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

// Структура за вектор од 3 елементи
struct Vector3 {
    double x[3];
    double norm() const {
        return sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
    }
};

// Функција f(x)
Vector3 f(Vector3 v) {
    double x1 = v.x[0], x2 = v.x[1], x3 = v.x[2];
    return {{
        pow(x1, 5) + pow(x2, 3) * pow(x3, 4) + 1,
        pow(x1, 2) * x2 * x3,
        pow(x3, 4) - 1
    }};
}

// Јакобијан J(x)
void get_jacobian(Vector3 v, double J[3][3]) {
    double x1 = v.x[0], x2 = v.x[1], x3 = v.x[2];
    J[0][0] = 5 * pow(x1, 4);   J[0][1] = 3 * pow(x2, 2) * pow(x3, 4); J[0][2] = 4 * pow(x2, 3) * pow(x3, 3);
    J[1][0] = 2 * x1 * x2 * x3; J[1][1] = pow(x1, 2) * x3;             J[1][2] = pow(x1, 2) * x2;
    J[2][0] = 0;               J[2][1] = 0;                          J[2][2] = 4 * pow(x3, 3);
}

// Решавање систем J*d = -f преку Гаусова елиминација
bool solve_linear(double A[3][3], Vector3 b, Vector3 &d) {
    double tempA[3][3];
    for(int i=0; i<3; i++) for(int j=0; j<3; j++) tempA[i][j] = A[i][j];
    double tempB[3] = {-b.x[0], -b.x[1], -b.x[2]};

    for (int i = 0; i < 3; i++) {
        int pivot = i;
        for (int j = i + 1; j < 3; j++)
            if (abs(tempA[j][i]) > abs(tempA[pivot][i])) pivot = j;
        swap(tempA[i], tempA[pivot]);
        swap(tempB[i], tempB[pivot]);

        if (abs(tempA[i][i]) < 1e-18) return false; // Сингуларна матрица

        for (int j = i + 1; j < 3; j++) {
            double factor = tempA[j][i] / tempA[i][i];
            for (int k = i; k < 3; k++) tempA[j][k] -= factor * tempA[i][k];
            tempB[j] -= factor * tempB[i];
        }
    }
    for (int i = 2; i >= 0; i--) {
        double sum = 0;
        for (int j = i + 1; j < 3; j++) sum += tempA[i][j] * d.x[j];
        d.x[i] = (tempB[i] - sum) / tempA[i][i];
    }
    return true;
}

// Едноставна пресметка на условен број (Infinity norm)
double condition_number(double A[3][3]) {
    double normA = 0;
    for(int i=0; i<3; i++) {
        double rowSum = abs(A[i][0]) + abs(A[i][1]) + abs(A[i][2]);
        if(rowSum > normA) normA = rowSum;
    }
    // За прецизна капа ни треба инверзна, овде само индикативно враќаме норма
    return normA; 
}

void solve_newton(Vector3 x0, bool damped) {
    Vector3 x = x0;
    double tol = 1e-9;
    int max_iter = 100;
    
    cout << "\nМетод: " << (damped ? "ПРИДУШЕН (Armijo)" : "СТАНДАРДЕН") << endl;
    cout << "Iter | corr | kappa | x1, x2, x3" << endl;
    cout << "--------------------------------------------------------" << endl;

    for (int k = 0; k < max_iter; k++) {
        double J[3][3];
        get_jacobian(x, J);
        double kappa = condition_number(J);

        Vector3 d;
        if (!solve_linear(J, f(x), d)) {
            cout << "Грешка: Јакобијанот е сингуларен!" << endl;
            break;
        }

        double lambda = 1.0;
        if (damped) {
            // Armijo-Goldstein едноставна варијанта (backtracking)
            double alpha = 1e-4;
            double f_norm_sq = pow(f(x).norm(), 2);
            while (lambda > 1e-10) {
                Vector3 next_test = {{x.x[0] + lambda*d.x[0], x.x[1] + lambda*d.x[1], x.x[2] + lambda*d.x[2]}};
                if (pow(f(next_test).norm(), 2) <= f_norm_sq * (1 - 2*alpha*lambda)) break;
                lambda *= 0.5;
            }
        }

        Vector3 x_new = {{x.x[0] + lambda*d.x[0], x.x[1] + lambda*d.x[1], x.x[2] + lambda*d.x[2]}};
        double corr = 0;
        for(int i=0; i<3; i++) corr += pow(x_new.x[i] - x.x[i], 2);
        corr = sqrt(corr);

        cout << fixed << setprecision(2) << setw(4) << k << " | " 
             << scientific << setprecision(2) << corr << " | " << kappa << " | "
             << fixed << setprecision(4) << x_new.x[0] << ", " << x_new.x[1] << ", " << x_new.x[2] << endl;

        if (corr < tol) {
            cout << "Конвергенција постигната во " << k+1 << " итерации." << endl;
            return;
        }
        x = x_new;
    }
    cout << "Нема конвергенција по " << max_iter << " итерации." << endl;
}

int main() {
    Vector3 start1 = {{-0.01, -0.01, -0.01}};
    Vector3 start2 = {{0.1, 0.1, 0.1}};

    cout << "--- ТЕСТ СО ПОЧЕТНА ТОЧКА 1 ---" << endl;
    solve_newton(start1, false);
    solve_newton(start1, true);

    cout << "\n--- ТЕСТ СО ПОЧЕТНА ТОЧКА 2 ---" << endl;
    solve_newton(start2, false);
    solve_newton(start2, true);

    return 0;
}
