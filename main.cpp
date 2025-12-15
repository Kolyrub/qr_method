#include <iostream>
#include <chrono>
#include <iomanip>
#include "solve.h"

using namespace std;
using namespace std::chrono;

int main(int argc, char* argv[]) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " n m eps k [filename]" << endl;
        cerr << "  n - размерность матрицы" << endl;
        cerr << "  m - количество выводимых значений" << endl;
        cerr << "  eps - точность нахождения собственных значений" << endl;
        cerr << "  k - номер формулы (0 - из файла)" << endl;
        cerr << "  filename - имя файла с матрицей (только при k=0)" << endl;
        return 1;
    }

    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    double eps = atof(argv[3]);
    int k = atoi(argv[4]);
    const char* filename = (argc >= 6 && k == 0) ? argv[5] : nullptr;

    if (k == 0 && filename == nullptr) {
        cerr << "Filename required when k = 0" << endl;
        return 1;
    }

    auto start = high_resolution_clock::now();

    solve_system(n, m, eps, k, filename);

    auto end = high_resolution_clock::now();
    auto duration = duration_cast<microseconds>(end - start);

    cout << "Время выполнения: " << fixed << setprecision(8) 
         << duration.count() / 1000000.0 << " s" << endl;

    return 0;
}