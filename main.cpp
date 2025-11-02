#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <string>

using matrix = std::vector<std::vector<double>>;
using vector = std::vector<double>;
const int N = 3;

void printVector(const vector& v, const std::string& name) {
    std::cout << name << " = { ";
    for (int i = 0; i < N; ++i) {
        std::cout << std::fixed << std::setprecision(6) << v[i];
        if (i < N - 1) std::cout << ", ";
    }
    std::cout << " }" << std::endl;
}
void printMatrix(const matrix& A, const vector& b) {
    std::cout << "--- Система A*x = b ---" << std::endl;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            std::cout << std::setw(8) << A[i][j] << " * x" << j + 1;
            if (j < N - 1) std::cout << " +";
        }
        std::cout << " = " << b[i] << std::endl;
    }
    std::cout << "---------------------------------" << std::endl;
}
double calculateDeterminant(const matrix& A) {
    double det = 0.0;
    det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
          A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
          A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    return det;
}
double calculateVectorNorm_Linf(const vector& v) {
    double norm = 0.0;
    for (int i = 0; i < N; ++i) {
        if (std::fabs(v[i]) > norm) {
            norm = std::fabs(v[i]);
        }
    }
    return norm;
}
double calculateMatrixNorm_Linf(const matrix& A) {
    double norm = 0.0;
    for (int i = 0; i < N; ++i) {
        double rowSum = 0.0;
        for (int j = 0; j < N; ++j) {
            rowSum += std::fabs(A[i][j]);
        }
        if (rowSum > norm) {
            norm = rowSum;
        }
    }
    return norm;
}
matrix invertMatrix(const matrix& A, double det) {
    matrix inv(N, vector(N));
    double invDet = 1.0 / det;
    inv[0][0] = (A[1][1] * A[2][2] - A[1][2] * A[2][1]) * invDet;
    inv[0][1] = (A[0][2] * A[2][1] - A[0][1] * A[2][2]) * invDet;
    inv[0][2] = (A[0][1] * A[1][2] - A[0][2] * A[1][1]) * invDet;
    inv[1][0] = (A[1][2] * A[2][0] - A[1][0] * A[2][2]) * invDet;
    inv[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[2][0]) * invDet;
    inv[1][2] = (A[0][2] * A[1][0] - A[0][0] * A[1][2]) * invDet;
    inv[2][0] = (A[1][0] * A[2][1] - A[1][1] * A[2][0]) * invDet;
    inv[2][1] = (A[0][1] * A[2][0] - A[0][0] * A[2][1]) * invDet;
    inv[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) * invDet;
    return inv;
}
double calculateConditionNumber(const matrix& A, double det) {
    if (std::fabs(det) < 1e-10) {
        std::cout << "  Матриця вироджена..." << std::endl;
        return 0.0;
    }
    matrix A_inv = invertMatrix(A, det);
    double normA = calculateMatrixNorm_Linf(A);
    double normA_inv = calculateMatrixNorm_Linf(A_inv);
    std::cout << "  Норма матриці ||A|| (L-inf): " << normA << std::endl;
    std::cout << "  Норма оберненої матриці ||A_inv|| (L-inf): " << normA_inv << std::endl;
    return normA * normA_inv;
}
vector solveCramer(const matrix& A, const vector& b, double detA) {
    vector x(N);
    if (std::fabs(detA) < 1e-10) {
        std::cout << "Визначник дорівнює нулю." << std::endl;
        return x;
    }
    matrix Ai = A;
    for (int i = 0; i < N; ++i) Ai[i][0] = b[i];
    double detA1 = calculateDeterminant(Ai);
    std::cout << "  det(A1) = " << detA1 << std::endl;
    x[0] = detA1 / detA;
    Ai = A;
    for (int i = 0; i < N; ++i) Ai[i][1] = b[i];
    double detA2 = calculateDeterminant(Ai);
    std::cout << "  det(A2) = " << detA2 << std::endl;
    x[1] = detA2 / detA;
    Ai = A;
    for (int i = 0; i < N; ++i) Ai[i][2] = b[i];
    double detA3 = calculateDeterminant(Ai);
    std::cout << "  det(A3) = " << detA3 << std::endl;
    x[2] = detA3 / detA;
    return x;
}
bool checkJacobiConvergence(const matrix& A) {
    std::cout << "Перевірка достатньої умови збіжності (сувора діагональна перевага):" << std::endl;
    bool converges = true;
    for (int i = 0; i < N; ++i) {
        double diag = std::fabs(A[i][i]);
        double rowSum = 0;
        std::cout << "  Рядок " << i + 1 << ": |" << std::setw(6) << A[i][i] << "| > ";
        for (int j = 0; j < N; ++j) {
            if (i != j) {
                rowSum += std::fabs(A[i][j]);
                std::cout << "|" << A[i][j] << "|";
                if (j < N - 1 && !(j + 1 == i && i == N-1) ) std::cout << " + ";
            }
        }
        std::cout << "  ?  (" << diag << " > " << rowSum << ")" << std::endl;
        if (diag <= rowSum) {
            std::cout << "  Умова НЕ виконана для рядка " << i + 1 << "." << std::endl;
            converges = false;
        } else {
             std::cout << "  Умова виконана." << std::endl;
        }
    }
    return converges;
}
vector solveJacobi(const matrix& A, const vector& b, double epsilon, int maxIter) {
    vector x(N, 0.0);
    vector x_new(N, 0.0);
    int k = 0;
    double norm = epsilon + 1.0;
    std::cout << "Використовуємо L-нескінченність норму (||v|| = max|v_i|) для умови зупинки." << std::endl;
    while (k < maxIter) {
        for (int i = 0; i < N; ++i) {
            double sum = 0.0;
            for (int j = 0; j < N; ++j) {
                if (i != j) {
                    sum += A[i][j] * x[j];
                }
            }
            x_new[i] = (b[i] - sum) / A[i][i];
        }
        vector diff(N);
        for (int i = 0; i < N; ++i) diff[i] = x_new[i] - x[i];
        norm = calculateVectorNorm_Linf(diff);
        if (k == 0) {
            std::cout << "  Ітерація " << k + 1 << ": Норма вектора ||x_new - x|| = " << std::fixed << std::setprecision(8) << norm << std::endl;
        }
        if (norm < epsilon) {
            break; 
        }
        x = x_new;
        k++;
    }
    std::cout << "  Остання ітерація " << k + 1 << ": Норма вектора ||x_new - x|| = " << std::fixed << std::setprecision(8) << norm << std::endl;
    if (k == maxIter) {
        std::cout << "\n  ПОПЕРЕДЖЕННЯ: Метод Якобі не зійшовся за " << maxIter << " ітерацій." << std::endl;
    } else {
        std::cout << "\n  Метод Якобі зійшовся за " << k + 1 << " ітерацій." << std::endl;
    }
    return x_new;
}

int main() {
    matrix A_original = {
        {0.64, -0.83, 4.2},
        {0.58, -0.83, 1.43},
        {0.86, 0.77, 0.88}
    };
    vector b_original = {2.23, 1.71, -0.54};

    std::cout << "=== РОЗВ'ЯЗОК ДЛЯ ОРИГІНАЛЬНОЇ СИСТЕМИ A*x = b ===" << std::endl;
    printMatrix(A_original, b_original);

    std::cout << "## 📈 Аналіз матриці A (Оригінал)" << std::endl;
    double detA = calculateDeterminant(A_original);
    std::cout << "Визначник матриці A (прямий метод): " << std::fixed << std::setprecision(7) << detA << std::endl;
    
    double condA = calculateConditionNumber(A_original, detA);
    std::cout << "Число обумовленості (L-inf норма): " << condA << std::endl;
    std::cout << "---------------------------------" << std::endl << std::endl;

    std::cout << "## 1️⃣  Метод Крамера (для A*x = b)" << std::endl;
    vector x_cramer = solveCramer(A_original, b_original, detA);
    printVector(x_cramer, "x_cramer (Точний розв'язок)");
    std::cout << "---------------------------------" << std::endl << std::endl;

    std::cout << "## 2️⃣  Метод Якобі" << std::endl;
    
    std::cout << "--- Перевірка збіжності ОРИГІНАЛЬНОЇ матриці A ---" << std::endl;
    bool converges = checkJacobiConvergence(A_original);
    std::cout << std::endl;

    double epsilon = 1e-6; 
    int maxIterations = 1000; 
    vector x_jacobi;

    if (converges) {
        std::cout << "Умова збіжності виконана. Запуск методу Якобі на A*x = b..." << std::endl;
        x_jacobi = solveJacobi(A_original, b_original, epsilon, maxIterations);
    } else {
        std::cout << "УВАГА: Умова збіжності для A не виконана." << std::endl;
        std::cout << "Перемикання на еквівалентну, збіжну систему A'*x = b' (отриману вручну)." << std::endl << std::endl;

        matrix A_prime = {
            {0.8409, 0.77, 0.0},
            {-0.031, -1.361, 0.0},
            {0.06, 0.0, 2.77}
        };
        vector b_prime = {-0.7052, 1.928, 0.52};

        std::cout << "--- Нова система A'*x = b' ---" << std::endl;
        printMatrix(A_prime, b_prime);

        std::cout << "--- Перевірка збіжності нової матриці A' ---" << std::endl;
        checkJacobiConvergence(A_prime);
        std::cout << std::endl;

        std::cout << "Запуск методу Якобі на A'*x = b' з точністю (epsilon) = " << epsilon << std::endl;
        x_jacobi = solveJacobi(A_prime, b_prime, epsilon, maxIterations);
    }

    printVector(x_jacobi, "x_jacobi");
    std::cout << "---------------------------------" << std::endl;

    std::cout << "\n=== ПІДСУМОК ===" << std::endl;
    printVector(x_cramer, "x_cramer (Точний)");
    printVector(x_jacobi, "x_jacobi (Збіжний)");

    return 0;
}
