"""Independent finite-dimensional diagnostics. All tests here use floating point."""
from math import comb, factorial, log2, sqrt
import numpy as np


def gram_vectors(q, size):
    """Work with the actual binomial amplitudes, without the certificate scaling."""
    k = np.arange(size)
    target = q**((k[:, None]-k)**2/2)
    a = np.zeros_like(target)
    for n in range(size):
        for t in range(n+1):
            a[n, t] = sqrt(comb(n, t) * (1-q)**t * q**(n-t))
    remaining = a.copy()
    residual = target.copy()
    blocks = np.zeros((size, size, size))
    for i in range(4):
        u = np.zeros_like(remaining)
        u[i] = remaining[i]
        for n in range(i+1, size):
            row = remaining[n].copy()
            row[i+1:] = 0
            if i == 1:
                row[0] = 0
            special = {
                2: [[-.98,.95], [-.86,-.52], [.62,-.71]],
                3: [[.23,.98,.67], [.45,.98,.01], [.44,.8,-.41]]
            }
            if i in special and 4 <= n <= 6:
                u[n, :i] = row[:i] * special[i][n-4]
                u[n, i] = (residual[i, n]-u[i]@u[n])/u[i, i]
            else:
                u[n] = row * (residual[i, n]/(u[i] @ row))
        if i == 0:
            u[1, 0] = remaining[1, 0]
        assert np.min(remaining**2-u**2) >= -1e-14
        remaining = np.sqrt(np.maximum(0, remaining**2-u**2))
        residual -= u @ u.T
        blocks += np.einsum("nt,mt->tnm", u, u)
    H = residual[4:, 4:]/(remaining[4:] @ remaining[4:].T)
    assert np.linalg.eigvalsh(H).min() > .0013
    blocks[:, 4:, 4:] += np.einsum("nt,mt,nm->tnm", remaining[4:], remaining[4:], H)
    assert np.max(abs(blocks.sum(axis=0)-target)) < 1e-11
    vectors = {}
    for t in range(size):
        K = blocks[t, t:, t:]/np.outer(a[t:, t], a[t:, t])
        assert np.linalg.eigvalsh(K).min() > -1e-10
        assert np.max(abs(np.diag(K)-1)) < 1e-10
        d, w = np.linalg.eigh(K)
        V = w*np.sqrt(np.maximum(d, 0))
        for i in range(t, size):
            vectors[t, i] = V[i-t]
    return vectors


def broadcast(q, size):
    eta = 1/(1+q)
    b = 1-eta
    xi = gram_vectors(q, size)
    # Construct both receiver indices and an explicit orthonormal environment.
    dim = sum(k*k for k in range(1, size+1))
    w = np.zeros((size, size, size, dim))
    for n in range(size):
        offset = 0
        for t in range(n+1):
            for x in range(t, n+1):
                y = n+t-x
                mult = factorial(n)/(factorial(n-x)*factorial(n-y)*factorial(t))
                weight = mult*b**(n-t)*(eta-b)**t
                row = np.kron(xi[t, x], xi[t, y])
                w[n, x, y, offset:offset+len(row)] = sqrt(weight)*row
            offset += (size-t)**2
    assert np.max(abs(w.reshape(size, -1)@w.reshape(size, -1).T-np.eye(size))) < 1e-10
    target = np.zeros((size, size, size, size))
    for n in range(size):
        for m in range(size):
            for ell in range(1+min(n, m)):
                target[n, n-ell, m, m-ell] = (
                    q**((n-m)**2/2)*sqrt(comb(n, ell)*comb(m, ell))
                    * eta**((n+m)/2-ell)*b**ell)
    for v in (w, w.swapaxes(1, 2)):
        a = v.reshape(size**2, -1)
        assert np.max(abs(a@a.T-target.reshape(size**2, size**2))) < 1e-10


def split(q, eta, N=7):
    """Test the finite polynomial approximation, including the degrading isometry."""
    a, b = eta*q, 1-eta
    R = np.array([comb(N, k)*(a/N)**k*q**(k*(k-1)) for k in range(N+1)])
    roots = np.roots(R[::-1])
    assert np.all(np.isreal(roots)) and np.max(roots.real) < 0
    factors = sorted(-1/roots.real, reverse=True)
    if a <= b:
        options = [(N, 1)]
    else:
        h = int(np.searchsorted(np.cumsum(factors), b))
        prob = (b-sum(factors[:h]))/factors[h]
        options = [(h, 1-prob), (h+1, prob)]
    mean_s = np.zeros(N+1)
    for h, weight in options:
        s = np.zeros(N+1)
        d = np.zeros(N+1)
        s[:h+1] = np.atleast_1d(np.poly(-np.array(factors[:h])))
        d[:N-h+1] = np.atleast_1d(np.poly(-np.array(factors[h:])))
        mean_s += weight*s
        # Apply the degrading isometry to the receiver in the success branch.
        T = np.zeros((N+1, N+1, N+1))
        for k in range(N+1):
            for j in range(k+1):
                T[k, j, k-j] = sqrt(s[j]*d[k-j]/R[k])
        assert np.max(abs(T.reshape(N+1, -1)@T.reshape(N+1, -1).T-np.eye(N+1))) < 1e-9
        for n in range(N+1):
            V = np.zeros_like(T)
            for k in range(n+1):
                V[n-k] = sqrt(weight*factorial(n)*R[k]*s[n-k])*T[k]
            assert np.max(abs(V-V.swapaxes(0, 1))) < 1e-10
    for n in range(N+1):
        assert factorial(n)*mean_s[n] <= b**n+1e-10
        assert factorial(n)*(R[n]-mean_s[n]) <= n*max(0, a-b)+1e-10
    assert abs(mean_s[1]-min(a, b)) < 1e-10


def entropy(*p):
    return sum(-x*log2(x) for x in p if x > 0)


def example():
    eta, q = .8, .5
    b = 1-eta
    a = eta*q
    print("eta=4/5, q=1/2. Predicted coefficient 1/5.")
    for m in (8, 24, 40):
        x = 2.0**(-m)
        det = (eta-a)*x*(1-x)
        small = 2*det/(1-b*x+sqrt((1-b*x)**2-4*det))
        # log1p avoids rounding away the contribution of the large eigenvalue.
        def near_one(y):
            return -(1-y)*np.log1p(-y)/np.log(2)
        low = entropy(eta*x)+near_one(eta*x)-entropy(b*x, small)-near_one(b*x+small)
        high = x+entropy((a-b)*x)+near_one((a-b)*x)
        assert low <= high
        print(f"E=2^(-{m}), lower and upper divided by E log2(1/E): "
              f"{low/(x*m):.6f}, {high/(x*m):.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for parameter in (.03, .15, .28, .4, .4133428573):
        broadcast(parameter, 10)
    print("Both receivers agree on all 100 matrix units at each of 5 q values (error < 1e-10).")
    for parameter in (.34, .6, .84):
        for eta in (.6, .8, .95):
            split(parameter, eta)
    print("9 degree-seven deformed-polynomial splits and degrading isometries passed.")
    example()
