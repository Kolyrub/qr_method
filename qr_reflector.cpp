#include <iostream>
#include <cmath>
#include "qr_reflector.h"

using namespace std;

void qr_decomposition_reflector(int n, double** A, double** Q) {
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            Q[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }
    
    for (int k = 0; k < n - 1; k++) {
        double norm = 0.0;
        for (int i = k; i < n; i++) {
            norm += A[i][k] * A[i][k];
        }
        norm = sqrt(norm);
        
        if (norm < 1e-15) continue;
        
        double alpha = -copysign(norm, A[k][k]);
        double r = sqrt(0.5 * (alpha * alpha - A[k][k] * alpha));
        
        if (fabs(r) < 1e-15) continue;
        
        double* v = new double[n - k];
        v[0] = (A[k][k] - alpha) / (2.0 * r);
        for (int i = k + 1; i < n; i++) {
            v[i - k] = A[i][k] / (2.0 * r);
        }
        
        // умножаем слева
        for (int j = k; j < n; j++) {
            double s = 0.0;
            for (int i = k; i < n; i++) {
                s += v[i - k] * A[i][j];
            }
            s *= 2.0;
            for (int i = k; i < n; i++) {
                A[i][j] -= s * v[i - k];
            }
        }
        
        // умножаем справа
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = k; j < n; j++) {
                s += Q[i][j] * v[j - k];
            }
            s *= 2.0;
            for (int j = k; j < n; j++) {
                Q[i][j] -= s * v[j - k];
            }
        }
        
        delete[] v;
    }
}


void apply_shift(int n, double** A, double shift) {
    for (int i = 0; i < n; i++) {
        A[i][i] -= shift;
    }
}


void qr_step_reflector(int n, double** A, double shift) {
    apply_shift(n, A, shift);
    
    double** Q = new double*[n];
    for (int i = 0; i < n; i++) {
        Q[i] = new double[n];
    }
    
    double** Acopy = new double*[n];
    for (int i = 0; i < n; i++) {
        Acopy[i] = new double[n];
        for (int j = 0; j < n; j++) {
            Acopy[i][j] = A[i][j];
        }
    }
    
    qr_decomposition_reflector(n, Acopy, Q);
    
    
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A[i][j] = 0.0;
            for (int k = 0; k < n; k++) {
                A[i][j] += Acopy[i][k] * Q[k][j];
            }
        }
        A[i][i] += shift;  
    }
    
    for (int i = 0; i < n; i++) {
        delete[] Q[i];
        delete[] Acopy[i];
    }
    delete[] Q;
    delete[] Acopy;
}