

def determinant(matrix):
    n = len(matrix)
    if n == 1:
        return matrix[0][0]
    if n == 2:
        return matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]
    det = 0
    for c in range(n):
        minor = [[matrix[i][j] for j in range(n) if j != c] for i in range(1, n)]
        det += ((-1)**c) * matrix[0][c] * determinant(minor)
    return det

def inverse(matrix):
    n = len(matrix)
    det = determinant(matrix)
    if det == 0:
        raise ValueError("Matrix is singular!")
    cofactors = []
    for i in range(n):
        cofactor_row = []
        for j in range(n):
            minor = [[matrix[x][y] for y in range(n) if y != j] 
                     for x in range(n) if x != i]
            cofactor_row.append(((-1)**(i+j)) * determinant(minor))
        cofactors.append(cofactor_row)
    
    adjugate = [[cofactors[j][i] for j in range(n)] for i in range(n)]
    inv = [[adjugate[i][j]/det for j in range(n)] for i in range(n)]
    return inv

def mat_vec_mul(matrix, vector):
    """Multiply matrix by vector"""
    n = len(matrix)
    return [sum(matrix[i][j]*vector[j] for j in range(n)) for i in range(n)]

def solve_gauss_seidel(A, b, tol=1e-4, max_iter=100, x0=None):
    n = len(A)
    x = [0.0]*n if x0 is None else x0[:]
    for _ in range(max_iter):
        x_new = x[:]
        for i in range(n):
            s1 = sum(A[i][j]*x_new[j] for j in range(i))       # use updated values
            s2 = sum(A[i][j]*x[j] for j in range(i+1, n))     # use old values
            x_new[i] = (b[i] - s1 - s2)/A[i][i]
        if max(abs(x_new[i]-x[i]) for i in range(n)) < tol:
            return x_new
        x = x_new
    return x



A = [
    [10, 2, -1],
    [-3, -6, 2],
    [1, 1, 5]
]

b = [27, -61.5, -21.5]



print("Determinant:", determinant(A))
print("Inverse:", inverse(A))
print("Solution (Cramer):", cramer(A, b))
print("Solution (Gauss - Seidel):", solve_gauss_seidel(A, b))
