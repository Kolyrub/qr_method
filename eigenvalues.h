#ifndef EIGENVALUES_H
#define EIGENVALUES_H

// QR-алгоритм нахождения всех собственных значений с отражениями
void qr_algorithm_reflector(int n, double** A, double* eigenvalues, double eps, int max_iter = 1000);

#endif