#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include "solve.h"
#include "eigenvalues.h"

using namespace std;

double formula(int k, int n, int i, int j) {
    if (k == 1) {
        return n - max(i, j) + 1;
    } else if (k == 2) {
        return max(i, j);
    } else if (k == 3) {
        return abs(i - j);
    } else if (k == 4) {
        return 1.0 / (i + j - 1);
    }
    return 0.0;
}

double** init_matrix(double** A, int n, int k, const char* filename) {
    if (k == 0) {
        ifstream file(filename);
        if (!file.is_open()) {
            cerr << "не открывается файл: " << filename << endl;
            exit(1);
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                file >> A[i][j];
                if (file.fail()) {
                    cerr << "не удалось считать матрицу из файла" << endl;
                    exit(1);
                }
            }
        }
        file.close();
    } else {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                A[i][j] = formula(k, n, i + 1, j + 1);
            }
        }
    }
    return A;
}

void print_matrix(int n, int m, double** A) {
    int rows = min(n, m);
    int cols = min(n, m);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            cout << " " << scientific << setw(10) << setprecision(3) << A[i][j];
        }
        cout << endl;
    }
}

void print_vector(int n, int m, double* x) {
    int size = min(n, m);
    for (int i = 0; i < size; i++) {
        cout << " " << scientific << setw(10) << setprecision(3) << x[i];
    }
    cout << endl;
}

double compute_trace(int n, double** A) {
    double trace = 0.0;
    for (int i = 0; i < n; i++) {
        trace += A[i][i];
    }
    return trace;
}

double compute_norm_frobenius(int n, double** A) {
    double norm = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            norm += A[i][j] * A[i][j];
        }
    }
    return norm;
}

double sum_eigenvalues(int n, double* eigenvalues) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += eigenvalues[i];
    }
    return sum;
}

double sum_squares_eigenvalues(int n, double* eigenvalues) {
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += eigenvalues[i] * eigenvalues[i];
    }
    return sum;
}

void solve_system(int n, int m, double eps, int k, const char* filename) {
    // Выделение памяти для матрицы
    double** A = new double*[n];
    for (int i = 0; i < n; i++) {
        A[i] = new double[n];
    }
    
    // Инициализация матрицы
    A = init_matrix(A, n, k, filename);
    
    cout << "Исходная матрица A:" << endl;
    print_matrix(n, m, A);
    
    // Сохранение исходной матрицы для вычисления невязок
    double** A_orig = new double*[n];
    for (int i = 0; i < n; i++) {
        A_orig[i] = new double[n];
        for (int j = 0; j < n; j++) {
            A_orig[i][j] = A[i][j];
        }
    }
    
    // Массив для собственных значений
    double* eigenvalues = new double[n];
    
    // Нахождение собственных значений QR-алгоритмом
    qr_algorithm_reflector(n, A, eigenvalues, eps, 1000);
    
    cout << "Найденные собственные значения:" << endl;
    print_vector(n, m, eigenvalues);
    
    // Вычисление невязок
    double trace_A = compute_trace(n, A_orig);
    double sum_eigen = sum_eigenvalues(n, eigenvalues);
    double residual1 = fabs(trace_A - sum_eigen);
    
    double norm_A = compute_norm_frobenius(n, A_orig);
    double sum_sqr_eigen = sum_squares_eigenvalues(n, eigenvalues);
    double residual2 = fabs(norm_A - sum_sqr_eigen);
    
    cout << "Невязка в первом инварианте (след): " 
         << scientific << setprecision(3) << residual1 << endl;
    cout << "Невязка во втором инварианте (норма): " 
         << scientific << setprecision(3) << residual2 << endl;
    
    // Освобождение памяти
    for (int i = 0; i < n; i++) {
        delete[] A[i];
        delete[] A_orig[i];
    }
    delete[] A;
    delete[] A_orig;
    delete[] eigenvalues;
}