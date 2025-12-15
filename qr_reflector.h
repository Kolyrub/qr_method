#ifndef QR_REFLECTOR_H
#define QR_REFLECTOR_H

// QR-разложение методом отражений для почти треугольной матрицы (по Богачеву §9.1.2)
void qr_decomposition_reflector(int n, double** A, double** Q);

// Один шаг QR-алгоритма с отражениями
void qr_step_reflector(int n, double** A, double shift);

#endif