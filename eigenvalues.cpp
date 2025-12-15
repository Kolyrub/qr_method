#include <iostream>
#include <cmath>
#include <algorithm>
#include "eigenvalues.h"
#include "hessenberg.h"
#include "qr_reflector.h"

using namespace std;


double wilkinson_shift(double a, double b, double c, double d) {

    double trace = a + d;
    double det = a * d - b * c;
    double discr = trace * trace / 4.0 - det;
    
    if (discr >= 0) {

        double sqrt_discr = sqrt(discr);
        double lambda1 = trace / 2.0 + sqrt_discr;
        double lambda2 = trace / 2.0 - sqrt_discr;
        

        if (fabs(lambda1 - d) < fabs(lambda2 - d)) {
            return lambda1;
        } else {
            return lambda2;
        }
    } else {
        return d;
    }
}


void qr_algorithm_reflector(int n, double** A, double* eigenvalues, double eps, int max_iter) {

    hessenberg_reduction(n, A);
    

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        bool converged = true;
        for (int i = 1; i < n; i++) {
            if (fabs(A[i][i-1]) > eps * (fabs(A[i-1][i-1]) + fabs(A[i][i]))) {
                converged = false;
                break;
            }
        }
        
        if (converged) {

            break;
        }
        
        double shift = 0.0;
        if (n >= 2) {

            int m = n - 1;
            double a = A[m-1][m-1];
            double b = A[m-1][m];
            double c = A[m][m-1];
            double d = A[m][m];
            shift = wilkinson_shift(a, b, c, d);
        } else {
            shift = A[0][0];
        }
        
        qr_step_reflector(n, A, shift);
        
        for (int i = 1; i < n; i++) {
            if (fabs(A[i][i-1]) < eps * 1e-2) {
                A[i][i-1] = 0.0;
            }
        }
    }
    
    if (iter == max_iter) {
        cerr << "Предупреждение: QR-алгоритм не сошелся за " << max_iter << " итераций" << endl;
    }
    

    for (int i = 0; i < n; i++) {
        eigenvalues[i] = A[i][i];
    }
    
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (fabs(eigenvalues[i]) < fabs(eigenvalues[j])) {
                swap(eigenvalues[i], eigenvalues[j]);
            }
        }
    }
}