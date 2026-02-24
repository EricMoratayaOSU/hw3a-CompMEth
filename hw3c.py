import math

def is_symmetric(A):
    n = len(A)
    for i in range(n):
        for j in range(n):
            if A[i][j] != A[j][i]:
                return False
    return True

def transpose(matrix):
    return [[matrix[j][i] for j in range(len(matrix))] for i in range(len(matrix[0]))]

def cholesky(A):
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    
    for j in range(n):
        sum_diag = sum(L[j][s] ** 2 for s in range(j))
        val = A[j][j] - sum_diag
        
        if val <= 0:
            return None
            
        L[j][j] = math.sqrt(val)
        
        for i in range(j + 1, n):
            sum_off = sum(L[i][s] * L[j][s] for s in range(j))
            L[i][j] = (A[i][j] - sum_off) / L[j][j]
            
    return L

def doolittle(A):
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    U = [[0.0] * n for _ in range(n)]
    
    for i in range(n):
        L[i][i] = 1.0
        for j in range(i, n):
            U[i][j] = A[i][j] - sum(L[i][s] * U[s][j] for s in range(i))
        for j in range(i + 1, n):
            L[j][i] = (A[j][i] - sum(L[j][s] * U[s][i] for s in range(i))) / U[i][i]
            
    return L, U

def forward_substitution(L, b):
    n = len(L)
    y = [0.0] * n
    for i in range(n):
        y[i] = (b[i] - sum(L[i][j] * y[j] for j in range(i))) / L[i][i]
    return y

def backward_substitution(U, y):
    n = len(U)
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (y[i] - sum(U[i][j] * x[j] for j in range(i + 1, n))) / U[i][i]
    return x

def solve_system(A, b):
    if is_symmetric(A):
        L = cholesky(A)
        if L is not None:
            LT = transpose(L)
            y = forward_substitution(L, b)
            x = backward_substitution(LT, y)
            return x, "Cholesky"
            
    L, U = doolittle(A)
    y = forward_substitution(L, b)
    x = backward_substitution(U, y)
    return x, "Doolittle"

def main():
    A1 = [
        [1.0, -1.0, 3.0, 2.0],
        [-1.0, 5.0, -5.0, -2.0],
        [3.0, -5.0, 19.0, 3.0],
        [2.0, -2.0, 3.0, 21.0]
    ]
    b1 = [15.0, -35.0, 94.0, 1.0]

    A2 = [
        [4.0, 2.0, 4.0, 0.0],
        [2.0, 2.0, 3.0, 2.0],
        [4.0, 3.0, 6.0, 3.0],
        [0.0, 2.0, 3.0, 9.0]
    ]
    b2 = [20.0, 36.0, 60.0, 122.0]

    x1, method1 = solve_system(A1, b1)
    print("--- System 1 Solution ---")
    print(f"Method used: {method1}")
    print(f"Solution vector x: {[round(val, 4) for val in x1]}\n")

    x2, method2 = solve_system(A2, b2)
    print("--- System 2 Solution ---")
    print(f"Method used: {method2}")
    print(f"Solution vector x: {[round(val, 4) for val in x2]}")

if __name__ == "__main__":
    main()