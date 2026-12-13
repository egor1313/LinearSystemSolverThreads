# Linear System Solver

Решение СЛУ методом вращений с распараллеливанием.

## Сборка

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

## Запуск


```bash
./build/linear_solver n m k p
```

Для матрицы из файла (`k = 0`):

```bash
./build/linear_solver n m 0 p path/to/matrix.txt
```

