#include <iostream>
#include <cmath>
#include "hessenberg.h"

using namespace std;

// Приведение матрицы к форме Хессенберга методом отражений (по Богачеву §15.1)
void hessenberg_reduction(int n, double** A) {
    // Вспомогательные массивы
    double* x = new double[n];  // вектор отражения
    double* w = new double[n];  // рабочий вектор для умножения
    
    for (int k = 0; k < n - 2; k++) {
        // 1. Вычисляем s_k = Σ|a_{jk}|², j = k+2..n-1 (формула 9)
        double s_k = 0.0;
        for (int i = k + 2; i < n; i++) {
            s_k += A[i][k] * A[i][k];
        }
        
        // 2. Вычисляем ||a_1^{(k-1)}|| (формула 10)
        double norm_a = sqrt(A[k+1][k] * A[k+1][k] + s_k);
        
        if (norm_a < 1e-15) continue;
        
        // 3. Формируем вектор x^{(k)} (формула 11)
        // x = (a_{k+1,k} - ||a_1||, a_{k+2,k}, ..., a_{n,k})^T
        x[0] = A[k+1][k] - norm_a;
        for (int i = k + 2; i < n; i++) {
            x[i - k - 1] = A[i][k];
        }
        
        // 4. Вычисляем норму x^{(k)} (формула 12)
        double norm_x = sqrt(x[0] * x[0] + s_k);
        
        if (norm_x < 1e-15) continue;
        
        // 5. Нормируем вектор x^{(k)} (формула 13)
        for (int i = 0; i < n - k - 1; i++) {
            x[i] /= norm_x;
        }
        
        // 6. Применяем отражение слева: A = (I - 2*x*x^T) * A
        // Умножаем только на подматрицу (строки k+1..n-1, столбцы k..n-1)
        
        // Сначала вычисляем w = 2 * x^T * A_подматрица
        for (int j = k; j < n; j++) {
            w[j - k] = 0.0;
            for (int i = 0; i < n - k - 1; i++) {
                w[j - k] += x[i] * A[k + 1 + i][j];
            }
            w[j - k] *= 2.0;
        }
        
        // Затем вычитаем: A = A - x * w^T
        for (int i = 0; i < n - k - 1; i++) {
            for (int j = k; j < n; j++) {
                A[k + 1 + i][j] -= x[i] * w[j - k];
            }
        }
        
        // 7. Применяем отражение справа: A = A * (I - 2*x*x^T)
        // Умножаем только на подматрицу (все строки, столбцы k+1..n-1)
        
        // Сначала вычисляем w = 2 * A_подматрица * x
        for (int i = 0; i < n; i++) {
            w[i] = 0.0;
            for (int j = 0; j < n - k - 1; j++) {
                w[i] += A[i][k + 1 + j] * x[j];
            }
            w[i] *= 2.0;
        }
        
        // Затем вычитаем: A = A - w * x^T
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n - k - 1; j++) {
                A[i][k + 1 + j] -= w[i] * x[j];
            }
        }
    }
    
    delete[] x;
    delete[] w;
}