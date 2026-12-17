import hashlib
import secrets
from typing import NamedTuple

n = 256 # = 2^8
q = 3329 # = 2^8 * 13 + 1

ZETA = 17

class ParameterSet(NamedTuple):
    name: str
    k: int
    eta_1: int
    eta_2: int
    d_u: int
    d_v: int

ML_KEM_512  = ParameterSet('ML-KEM-512',  k=2, eta_1=3, eta_2=2, d_u=10, d_v=4)
ML_KEM_768  = ParameterSet('ML-KEM-768',  k=3, eta_1=2, eta_2=2, d_u=10, d_v=4)
ML_KEM_1024 = ParameterSet('ML-KEM-1024', k=4, eta_1=2, eta_2=2, d_u=11, d_v=5)

BitArray = list[int]

def BitRev7(r: int) -> int:
    return sum(((r >> i) & 1) << (6 - i) for i in range(7))

def BitsToBytes(b: BitArray) -> bytes:
    assert(len(b) > 0 and len(b) % 8 == 0)
    B = bytearray(len(b)//8)
    for i in range(len(b)):
        # 𝐵 [⌊𝑖/8⌋] ← 𝐵 [⌊𝑖/8⌋] + 𝑏[𝑖] ⋅ 2^(𝑖 mod 8)
        B[i//8] += b[i] << (i % 8)
    return bytes(B)

def BytesToBits(B: bytes) -> BitArray:
    C = bytearray(B)
    b: BitArray = [0] * 8 * len(C)
    for i in range(len(C)):
        for j in range(8):
            b[8*i + j] = C[i] % 2
            C[i] //= 2
    return b

def ByteEncode(F: list[int], d: int) -> bytes:
    assert(len(F) == 256)
    assert(type(d) is int and 0 < d and d < 13)
    b: BitArray = [0] * 256 * d
    for i in range(256):
        a = F[i]
        for j in range(d):
            b[i*d + j] = a % 2
            a = (a - b[i*d + j]) // 2 # a - b[i*d + j] always even
    return BitsToBytes(b)

def ByteDecode(B: bytes, d: int) -> list[int]:
    assert(type(d) is int and 0 < d and d < 13)
    assert(type(B) is bytes and len(B) == 32*d)
    m = 2**d if d != 12 else q
    F = [0] * 256
    b = BytesToBits(B)
    for i in range(256):
        F[i] = sum((b[i*d + j]) << j for j in range(d)) % m
    return F

def XOF_Init():
    # Only here to match spec
    return hashlib.shake_128

def XOF_Absorb(ctx, B: bytes):
    assert(type(B) is bytes and len(B) == 34)
    # REMINDER: DO NOT USE ANY OF THIS CODE
    return (ctx(B), 0)

def XOF_Squeeze(ctx, n: int):
    assert(type(n) is int and 0 < n)
    h, offset = ctx
    return (h, offset + n), h.digest(offset + n)[offset:]

def SampleNTT(B: bytes) -> list[int]:
    ctx = XOF_Init()
    ctx = XOF_Absorb(ctx, B)
    j = 0
    a = [0] * 256
    while j < 256:
        (ctx, C) = XOF_Squeeze(ctx, 3)
        d_1 = C[0] + 256 * (C[1] % 16)
        d_2 = (C[1] // 16) + 16 * C[2]
        if d_1 < q:
            a[j] = d_1
            j += 1
        if d_2 < q and j < 256:
            a[j] = d_2
            j += 1
    return a

def SamplePolyCBD(B: bytes, eta: int) -> list[int]:
    assert(type(eta) is int and eta in (2, 3))
    assert(type(B) is bytes and len(B) == 64 * eta)
    f = [0] * 256
    b = BytesToBits(B)
    for i in range(256):
        x = sum(b[2*i*eta + j] for j in range(eta))
        y = sum(b[2*i*eta + eta + j] for j in range(eta))
        f[i] = (x - y) % q
    return f

def NTT(f: list[int]) -> list[int]:
    assert(type(f) is list  and len(f) == 256)
    assert(all(type(a) is int for a in f))
    f_hat = f.copy()
    i = 1
    length = 128
    while length >= 2:
        for start in range(0, 256, 2*length):
            zeta = ZETA**BitRev7(i) % q
            i += 1
            for j in range(start, start+length, 1):
                t = (zeta * f_hat[j + length]) % q
                f_hat[j + length] = (f_hat[j] - t) % q
                f_hat[j] = (f_hat[j] + t) % q

        length //= 2
    return f_hat

def NTT_inverse(f_hat: list[int]) -> list[int]:
    assert(type(f_hat) is list and len(f_hat) == 256)
    assert(all(type(a) is int for a in f_hat))
    f = f_hat.copy()
    i = 127
    length = 2
    while length <= 128:
        for start in range(0, 256, 2*length):
            zeta = ZETA**BitRev7(i) % q
            i -= 1
            for j in range(start, start+length, 1):
                t = f[j]
                f[j] = (t + f[j+length]) % q
                f[j+length] = zeta * (f[j+length] - t) % q
        length *= 2
    f = [(a * 3303) % q for a in f]
    return f

def BaseCaseMultiply(a0, a1, b0, b1, gamma) -> (int, int):
    assert(type(a0) is int and 0 <= a0 and a0 < q)
    assert(type(a1) is int and 0 <= a1 and a1 < q)
    assert(type(b0) is int and 0 <= b0 and b0 < q)
    assert(type(b1) is int and 0 <= b1 and b1 < q)
    assert(type(gamma) is int and 0 <= gamma and gamma < q)
    c0 = (a0 * b0 + a1 * b1 * gamma) % q
    c1 = (a0 * b1 + a1 * b0)         % q
    return (c0, c1)

def MultiplyNTTs(f: list, g: list) -> list:
    assert(type(f) is list and len(f) == 256)
    assert(all(0 <= a and a < q for a in f))
    assert(type(g) is list and len(g) == 256)
    assert(all(0 <= a and a < q for a in g))
    h = [0] * 256
    for i in range(128):
        h[2*i], h[2*i+1] = BaseCaseMultiply(f[2*i], f[2*i+1], g[2*i], g[2*i+1], pow(ZETA, 2*BitRev7(i)+1, q))
    return h

def PRF(s: bytes, b: bytes, eta: int) -> bytes:
    assert(type(s) is bytes and len(s) == 32)
    assert(type(b) is bytes and len(b) == 1)
    assert(eta in (2, 3))
    return hashlib.shake_256(s + b).digest(64 * eta)

def G(c: bytes) -> (bytes, bytes):
    assert(type(c) is bytes and 0 < len(c))
    h = hashlib.sha3_512(c).digest()
    return (h[:32], h[32:])

def H(s: bytes) -> bytes:
    assert(type(s) is bytes)
    return hashlib.sha3_256(s).digest()

def J(s: bytes) -> bytes:
    assert(type(s) is bytes)
    return hashlib.shake_256(s).digest(32)

def AddNTTs(a: list, b: list) -> list:
    assert(type(a) is list and len(a) == 256)
    assert(all(type(x) is int and 0 <= x and x < q for x in a))
    assert(type(b) is list and len(b) == 256)
    assert(all(type(x) is int and 0 <= x and x < q for x in b))
    c = [0] * 256
    for i in range(256):
        c[i] = (a[i] + b[i]) % q
    return c


def MatMultiplyNTTs(A: list, x: list) -> list:
    assert(type(A) is list and all(type(row) is list for row in A))
    assert(all(type(f) is list and len(f) == 256 for row in A for f in row))
    assert(all(type(a) is int and 0 <= a and a < q for row in A for f in row for a in f))
    assert(type(x) is list and all(type(f) is list and len(f) == 256 for f in x))
    assert(all(type(a) is int and 0 <= a and a < q for f in x for a in f))
    assert(all(len(A) == len(row) for row in A))
    assert(len(A) == len(x))
    output = [0] * len(A)
    for i in range(len(A)):
        output[i] = [0] * 256
        for j in range(len(A)):
            output[i] = AddNTTs(output[i], MultiplyNTTs(A[i][j], x[j]))
    return output


def MatTranspose(A: list) -> list:
    assert(type(A) is list and all(type(row) is list for row in A))
    assert(all(type(f) is list and len(f) == 256 for row in A for f in row))
    assert(all(type(a) is int and 0 <= a and a < q for row in A for f in row for a in f))
    assert(all(len(A) == len(row) for row in A))
    output = [0] * len(A)
    for i in range(len(A)):
        output[i] = [0] * len(A)
        for j in range(len(A)):
            output[i][j] = A[j][i].copy()
    return output


def DotProductNTTs(u: list, v: list) -> list:
    assert(type(u) is list and all(type(f) is list and len(f) == 256 for f in u))
    assert(all(type(a) is int and 0 <= a and a < q for f in u for a in f))
    assert(type(v) is list and all(type(f) is list and len(f) == 256 for f in v))
    assert(all(type(a) is int and 0 <= a and a < q for f in v for a in f))
    assert(len(u) == len(v))
    z = [0] * 256
    for j in range(len(u)):
        z = AddNTTs(z, MultiplyNTTs(u[j], v[j]))
    return z


def K_PKE_KeyGen(params: ParameterSet, d: bytes) -> (bytes, bytes):
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    assert(type(d) is bytes and len(d) == 32)
    k, eta_1 = params.k, params.eta_1
    rho, sigma = G(d + bytes([k]))
    N = 0
    A_hat = [0] * k
    for i in range(k):
        A_hat[i] = [0] * k
        for j in range(k):
            A_hat[i][j] = SampleNTT(rho + bytes([j]) + bytes([i]))
    s = [0] * k
    for i in range(k):
        s[i] = SamplePolyCBD(PRF(sigma, bytes([N]), eta_1), eta_1)
        N += 1
    e = [0] * k
    for i in range(k):
        e[i] = SamplePolyCBD(PRF(sigma, bytes([N]), eta_1), eta_1)
        N += 1
    s_hat = [NTT(f) for f in s]
    e_hat = [NTT(f) for f in e]

    As_hat = MatMultiplyNTTs(A_hat, s_hat)
    t_hat = [AddNTTs(As_hat[i], e_hat[i]) for i in range(k)]
    
    ek_pke = b''.join(ByteEncode(f, 12) for f in t_hat) + rho
    dk_pke = b''.join(ByteEncode(f, 12) for f in s_hat)
    return (ek_pke, dk_pke)

def Compress(x: int, d: int) -> int:
    assert(type(x) is int and 0 <= x and x < q)
    assert(type(d) is int and 0 < d and d < 12)
    # ⌈(2^𝑑/𝑞) ⋅ 𝑥⌋ mod 2^𝑑, rounding with ⌈𝑎/𝑏⌋ = ⌊(2𝑎 + 𝑏)/(2𝑏)⌋
    return ((2 * 2**d * x + q) // (2 * q)) % 2**d

def Decompress(y: int, d: int) -> int:
    assert(type(d) is int and 0 < d and d < 12)
    assert(type(y) is int and 0 <= y and y < 2**d)
    # ⌈(𝑞/2^𝑑) ⋅ 𝑦⌋
    return (2 * q * y + 2**d) // (2 * 2**d)

def K_PKE_Encrypt(params: ParameterSet, ek_pke: bytes, m: bytes, r: bytes) -> bytes:
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    k, eta_1, eta_2, d_u, d_v = params.k, params.eta_1, params.eta_2, params.d_u, params.d_v
    assert(type(ek_pke) is bytes and len(ek_pke) == 384*k + 32)
    assert(type(m) is bytes and len(m) == 32)
    assert(type(r) is bytes and len(r) == 32)
    N = 0
    t_hat = [ByteDecode(ek_pke[384*i : 384*(i+1)], 12) for i in range(k)]
    rho = ek_pke[384 * k : 384 * k + 32]
    A_hat = [0] * k
    for i in range(k):
        A_hat[i] = [0] * k
        for j in range(k):
            A_hat[i][j] = SampleNTT(rho + bytes([j]) + bytes([i]))
    y = [0] * k
    for i in range(k):
        y[i] = SamplePolyCBD(PRF(r, bytes([N]), eta_1), eta_1)
        N += 1
    e_1 = [0] * k
    for i in range(k):
        e_1[i] = SamplePolyCBD(PRF(r, bytes([N]), eta_2), eta_2)
        N += 1
    e_2 = SamplePolyCBD(PRF(r, bytes([N]), eta_2), eta_2)
    y_hat = [NTT(a) for a in y]
    ATy_hat = MatMultiplyNTTs(MatTranspose(A_hat), y_hat)
    u = [AddNTTs(NTT_inverse(ATy_hat[i]), e_1[i]) for i in range(k)]
    mu = [Decompress(b, 1) for b in ByteDecode(m, 1)]
    nu = AddNTTs(AddNTTs(NTT_inverse(DotProductNTTs(t_hat, y_hat)), e_2), mu)
    c_1 = b''.join(ByteEncode([Compress(a, d_u) for a in f], d_u) for f in u)
    c_2 = ByteEncode([Compress(a, d_v) for a in nu], d_v)
    return c_1 + c_2

def K_PKE_Decrypt(params: ParameterSet, dk_pke: bytes, c: bytes) -> bytes:
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    k, eta_1, eta_2, d_u, d_v = params.k, params.eta_1, params.eta_2, params.d_u, params.d_v
    assert(type(dk_pke) is bytes and len(dk_pke) == 384 * k)
    assert(type(c) is bytes and len(c) == 32 * (d_u * k + d_v))
    c_1 = c[0: 32 * d_u * k]
    c_2 = c[32 * d_u * k : 32 * (d_u * k + d_v)]
    u_prime = [[Decompress(a, d_u) for a in ByteDecode(c_1[32*d_u*i : 32*d_u*(i+1)], d_u)] for i in range(k)]
    v_prime = [Decompress(a, d_v) for a in ByteDecode(c_2, d_v)]
    s_hat = [ByteDecode(dk_pke[384*i : 384*(i+1)], 12) for i in range(k)]
    su = NTT_inverse(DotProductNTTs(s_hat, [NTT(f) for f in u_prime]))
    w = [(v_prime[i] - su[i]) % q for i in range(256)]
    m = ByteEncode([Compress(a, 1) for a in w], 1)
    return m

def ML_KEM_KeyGen_internal(params: ParameterSet, d: bytes, z: bytes) -> (bytes, bytes):
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    assert(type(d) is bytes and len(d) == 32)
    assert(type(z) is bytes and len(z) == 32)
    ek_pke, dk_pke = K_PKE_KeyGen(params, d)
    ek = ek_pke
    dk = dk_pke + ek + H(ek) + z
    return (ek, dk)

def ML_KEM_Encaps_internal(params: ParameterSet, ek: bytes, m: bytes) -> (bytes, bytes):
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    assert(type(ek) is bytes and len(ek) == 384 * params.k + 32)
    assert(type(m) is bytes and len(m) == 32)
    K, r = G(m + H(ek))
    c = K_PKE_Encrypt(params, ek, m, r)
    return (K, c)

def ML_KEM_Decaps_internal(params: ParameterSet, dk: bytes, c: bytes) -> bytes:
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    k, d_u, d_v = params.k, params.d_u, params.d_v
    assert(type(dk) is bytes and len(dk) == 768 * k + 96)
    assert(type(c) is bytes and len(c) == 32 * (d_u * k + d_v))
    dk_pke = dk[0 : 384 * k]
    ek_pke = dk[384 * k : 768 * k + 32]
    h = dk[768 * k + 32 : 768 * k + 64]
    z = dk[768 * k + 64 : 768 * k + 96]
    m_prime = K_PKE_Decrypt(params, dk_pke, c)
    K_prime, r_prime = G(m_prime + h)
    K_bar = J(z + c)
    c_prime = K_PKE_Encrypt(params, ek_pke, m_prime, r_prime)
    if c != c_prime:
        K_prime = K_bar
    return K_prime

def ML_KEM_KeyGen(params: ParameterSet) -> (bytes, bytes):
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    # This is not to be used under any circumstances
    d = secrets.token_bytes(32)
    z = secrets.token_bytes(32)
    if d is None or z is None:
        raise Exception
    return ML_KEM_KeyGen_internal(params, d, z)

def ML_KEM_Encaps(params: ParameterSet, ek: bytes) -> (bytes, bytes):
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    assert(type(ek) is bytes and len(ek) == 384 * params.k + 32)
    # Modulus check: every coefficient of t_hat must already be reduced mod q
    for i in range(params.k):
        t = ek[384 * i : 384 * (i + 1)]
        assert(ByteEncode(ByteDecode(t, 12), 12) == t)
    # This is not to be used under any circumstances
    m = secrets.token_bytes(32)
    if m is None:
        raise Exception
    return ML_KEM_Encaps_internal(params, ek, m)

def ML_KEM_Decaps(params: ParameterSet, dk: bytes, c: bytes) -> bytes:
    assert(params in (ML_KEM_512, ML_KEM_768, ML_KEM_1024))
    k, d_u, d_v = params.k, params.d_u, params.d_v
    assert(type(dk) is bytes and len(dk) == 768 * k + 96)
    assert(type(c) is bytes and len(c) == 32 * (d_u * k + d_v))
    # Hash check: the stored H(ek) must match ek
    assert(H(dk[384 * k : 768 * k + 32]) == dk[768 * k + 32 : 768 * k + 64])
    return ML_KEM_Decaps_internal(params, dk, c)