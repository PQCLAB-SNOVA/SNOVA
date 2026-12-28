# SPDX-License-Identifier: MIT
#
# SNOVA implementation in Python for q=16
#
# Requires numpy and galois: pip install numpy galois
#
# This is a port of snova.sage, which is the master version. The functions follow the
# order of the algorithms in the SNOVA specification, and their comments name the
# algorithm they implement.
#
# Copyright (c) 2026 SNOVA TEAM

import galois
from hashlib import shake_128, shake_256
import numpy as np
import traceback
import sys

try:
    import nistrng
except ImportError:
    print('Error importing nistrng')
    print('Try: export PYTHONPATH=`pwd`')
    quit()

################################################################

# SNOVA parameters


recommended = {
    'SNOVA_I_K': [29, 3, 16, 4, 8, 5],
    'SNOVA_I_B': [27, 4, 16, 4, 6, 5],
    'SNOVA_I_S': [27, 5, 16, 4, 4, 5],

    'SNOVA_III_K': [38, 4, 16, 4, 8, 7],
    'SNOVA_III_B': [38, 5, 16, 4, 6, 7],
    'SNOVA_III_S': [38, 6, 16, 4, 5, 7],

    'SNOVA_V_K': [40, 4, 16, 5, 8, 6],
    'SNOVA_V_B': [40, 5, 16, 5, 6, 6],
    'SNOVA_V_S': [40, 6, 16, 5, 5, 6],
}


if len(sys.argv) > 3:
    print('Usage: python3 snova.py <name> <num-kats>')
    quit()
elif len(sys.argv) > 1:
    name = sys.argv[1]
    aes = name.endswith('_AES')
    num = int(sys.argv[2]) if len(sys.argv) > 2 else 1
else:
    name = 'SNOVA_I_S'
    num = 1
    aes = False

v, o, q, l, r, m1 = recommended[name.replace('_AES', '')]

################################################################

# Derived parameters and constants

n = v + o
n_alpha = l * r + 2 * r

if q != 16:
    raise Exception('q must be 16')

GF_q = galois.GF(16)

# The S matrix
S = [[abs(8 - (i + j)) for j in range(l)] for i in range(l)]
if l == 5:
    S[4][4] = 9
S = GF_q(S)

# The powers S^0, ..., S^{l-1}
S_power = [GF_q([[1 if i == j else 0 for j in range(l)] for i in range(l)])]
for i in range(1, l):
    S_power.append(S_power[i - 1] @ S)


################################################################
# Utilities

def zeromatrix(a, b):
    # The a x b zero matrix
    return GF_q([[0 for _ in range(b)] for _ in range(a)])


def otimes(A, n_o):
    # The block-diagonal matrix with n_o copies of A
    I = [[1 if i == j else 0 for j in range(n_o)] for i in range(n_o)]
    return np.kron(GF_q(I), A)


def gen_a_FqS(coefs):
    # The element sum_i coefs[i] * S^i of $\mathbb{F}_{q}[S]$
    F = zeromatrix(l, l)
    for i in range(l):
        F += np.multiply(S_power[i], GF_q(coefs[i]))
    return F


def blocks_to_matrix(data, offset, rows, cols):
    # A matrix of rows x cols blocks of size l x l, read block by block from data[offset:]
    return GF_q([[data[offset + (((i1 // l) * cols + (j1 // l)) * l + (i1 % l)) * l + (j1 % l)]
                  for j1 in range(cols * l)] for i1 in range(rows * l)])


def matrix_to_blocks(M, rows, cols):
    # The inverse of blocks_to_matrix
    return [M[ni * l + i1, nj * l + j1] for ni in range(rows) for nj in range(cols) for i1 in range(l) for j1 in range(l)]


################################################################
# Conversion between field elements and bytes

def compress_gf(data):
    # Convert elements of $\mathbb{F}_{q}$ to bytes
    res = []
    idx = 0
    while idx < len(data):
        val = int(data[idx])
        idx += 1
        if idx < len(data):
            val += 16 * int(data[idx])
        idx += 1
        res.append(val)
    return bytes(res)


def expand_gf(data):
    # Convert bytes to elements of $\mathbb{F}_{q}$
    res = []
    idx = 0
    while idx < len(data):
        res.append(data[idx] % 16)
        res.append(data[idx] // 16)
        idx += 1
    return GF_q(res)


################################################################
# Key generation

def expand_T12(sk_seed):
    # Generate the secret matrix $T^{12}$
    coef = expand_gf(shake_256(sk_seed).digest((o * v * l + 1) // 2))
    return GF_q(np.block([[gen_a_FqS(coef[(ni * o + nj) * l:]) for nj in range(o)] for ni in range(v)]))


def snova_xof(pk_seed):
    # Public key expansion
    num_pub_bytes = (m1 * (v * v + 2 * v * o) * l**2 + 1) // 2

    if aes:
        return nistrng.aesctr(pk_seed, num_pub_bytes)

    # $\texttt{SNOVA{\_}SHAKE}$: SHAKE128 in blocks of 168 bytes, with an 8-byte little-endian block index
    blocks = (num_pub_bytes + 167) // 168
    res = bytearray()
    for i in range(blocks):
        blockseed = bytearray(pk_seed)
        for j in range(8):
            blockseed.append((i >> (8 * j)) % 256)
        res += shake_128(blockseed).digest(168)
    return bytes(res[:num_pub_bytes])


def gen_ABQ():
    # Generate public ABQ

    def create_AB(data, r1, r2):
        # Improve public matrices
        M = GF_q([[data[i * r2 + j] for j in range(r2)] for i in range(r1)])

        if l == r1 and l == r2:
            f1 = 1
            while np.linalg.det(M) == 0 and f1 < q:
                M += np.multiply(GF_q(f1), S)
                f1 += 1
            if np.linalg.det(M) == 0:
                raise Exception('No invertible matrix found')
        return M

    NUM_ABQ = o * n_alpha * (r * (r + l) + 2 * l)
    seed = b'SNOVA_ABQ'
    abqbytes = shake_256(seed).digest(NUM_ABQ)
    abqdata = expand_gf(abqbytes)

    A = [create_AB(abqdata[i * r**2:], r, r) for i in range(o * n_alpha)]
    B = [create_AB(abqdata[o * n_alpha * r**2 + i * l * r:], r, l) for i in range(o * n_alpha)]
    q1 = [abqdata[o * n_alpha * r * (r + l) + i * l:] for i in range(o * n_alpha)]
    q2 = [abqdata[o * n_alpha * r * (r + l) + o * n_alpha * l + i * l:] for i in range(o * n_alpha)]
    Q1 = [gen_a_FqS(q1[i]) for i in range(o * n_alpha)]
    Q2 = [gen_a_FqS(q2[i]) for i in range(o * n_alpha)]

    return A, B, q1, q2, Q1, Q2


def expand_public(pk_seed):
    # Generate the random part of public key
    data = expand_gf(snova_xof(pk_seed))

    n_11 = v * v * l**2
    n_12 = v * o * l**2
    offset_12 = m1 * n_11
    offset_21 = offset_12 + m1 * n_12

    P11 = [blocks_to_matrix(data, mi * n_11, v, v) for mi in range(m1)]
    P12 = [blocks_to_matrix(data, offset_12 + mi * n_12, v, o) for mi in range(m1)]
    P21 = [blocks_to_matrix(data, offset_21 + mi * n_12, o, v) for mi in range(m1)]

    return P11, P12, P21


def compress_p22(P22):
    # Pack the generated public key as bytes
    return compress_gf([x for mi in range(m1) for x in matrix_to_blocks(P22[mi], o, o)])


def expand_p22(p22bytes):
    # Expand public key
    data = expand_gf(p22bytes)
    return [blocks_to_matrix(data, mi * o**2 * l**2, o, o) for mi in range(m1)]


def hash_pk(pk):
    # The public key digest. For l <= 2 only the first 1024 bytes of the public key are hashed
    return shake_256(pk if l > 2 else pk[:1024]).digest(48)


def genkeys(seed):
    # Generate Secret and Public keys from 48 random bytes
    pk_seed = seed[:16]
    sk_seed = seed[16:]

    T12 = expand_T12(sk_seed)
    P11, P12, P21 = expand_public(pk_seed)
    P22 = [-(T12.T @ (P11[mi] @ T12 + P12[mi]) + P21[mi] @ T12) for mi in range(m1)]

    pk = pk_seed + compress_p22(P22)
    sk = pk_seed + sk_seed + hash_pk(pk)
    return sk, pk


################################################################
# Signature generation

def hash_combined(msg, pk_d, salt):
    # Get message hash in $\mathbb{F}_{q}$
    res = shake_256(pk_d + shake_256(msg).digest(64) + salt).digest((o * l * r + 1) // 2)
    return list(expand_gf(res)[:o * l * r])


def expand_sk(sk):
    # Expand secret key
    pk_seed = sk[:16]
    sk_seed = sk[16:48]
    pk_d = sk[48:]

    T12 = expand_T12(sk_seed)
    P11, P12, P21 = expand_public(pk_seed)
    F11 = P11
    F12 = [P11[mi] @ T12 + P12[mi] for mi in range(m1)]
    F21 = [T12.T @ P11[mi] + P21[mi] for mi in range(m1)]

    return sk_seed, pk_d, T12, F11, F12, F21


def gen_vinegar(sk_seed, msg, salt, num_sign):
    # Assign values to vinegar variables, from the secret key seed, the message, the salt and the attempt number
    v_state = shake_256(sk_seed + shake_256(msg).digest(64) + salt + num_sign.to_bytes(1, 'little'))
    vinegar_gf = expand_gf(v_state.digest((v * l * r + 1) // 2))
    return GF_q([[vinegar_gf[i * r + j] for j in range(r)] for i in range(v * l)])


def eval_whipped_map(U, P, nvar, A, B, q1, q2):
    # Evaluate sum_alpha A * U^T * Q1^{(x)nvar} * P[i'] * Q2^{(x)nvar} * U * B for each of the o equations.
    # Used for the vinegar part of the central map (U = V, P = F11) and for the public map (U = sig, P = P).
    # Two-step evaluation: D[i'][a][b] = U^T * (S^{(x)nvar})^a * P[i'] * (S^{(x)nvar})^b * U
    # Returns the o matrices of size r x l as a vector, in the order (i, r, l)
    S_times = [otimes(S_power[a], nvar) for a in range(l)]
    D = [[[U.T @ S_times[a] @ P[mi] @ S_times[b] @ U
           for b in range(l)] for a in range(l)] for mi in range(m1)]

    res = []
    for mi in range(o):
        Fi = zeromatrix(r, l)
        for alpha in range(n_alpha):
            mia = mi * n_alpha + alpha
            mi_prime = (mi + alpha) % m1
            pqq = zeromatrix(r, r)
            for a in range(l):
                for b in range(l):
                    pqq += np.multiply(GF_q(q1[mia][a]) * GF_q(q2[mia][b]), D[mi_prime][a][b])
            Fi += A[mia] @ pqq @ B[mia]
        res += [Fi[i1, j1] for i1 in range(r) for j1 in range(l)]
    return res


def oil_coefficients(V, F12, F21, A, B, Q1, Q2):
    # Compute the coefficient matrix of the oil variable
    G = zeromatrix(o * l * r, o * l * r)
    for mi in range(o):
        for alpha in range(n_alpha):
            mia = mi * n_alpha + alpha
            mi_prime = (mi + alpha) % m1

            H_1 = otimes(Q1[mia], o) @ F21[mi_prime] @ otimes(Q2[mia], v) @ V @ B[mia]
            H_2 = A[mia] @ V.T @ otimes(Q1[mia], v) @ F12[mi_prime] @ otimes(Q2[mia], o)

            for i0 in range(o):
                for i1 in range(l):
                    for i2 in range(r):
                        for j1 in range(l):
                            for j2 in range(r):
                                val = H_1[i0 * l + j1, i1] * A[mia][i2, j2] \
                                    + H_2[i2, i0 * l + j1] * B[mia][j2, i1]
                                G[mi * l * r + i2 * l + i1, i0 * l * r + j1 * r + j2] += GF_q(val)
    return G


def sign(sk, msg, srbdg):
    # Sign message
    salt = srbdg.random_bytes(16)

    sk_seed, pk_d, T12, F11, F12, F21 = expand_sk(sk)
    A, B, q1, q2, Q1, Q2 = gen_ABQ()
    msg_hash = hash_combined(msg, pk_d, salt)

    num_sign = 0
    while True:
        num_sign += 1
        if num_sign == 255:
            raise Exception('Signing failed')

        V = gen_vinegar(sk_seed, msg, salt, num_sign)
        F_vv = eval_whipped_map(V, F11, v, A, B, q1, q2)
        msg_vv = GF_q([msg_hash[idx] - F_vv[idx] for idx in range(o * l * r)])
        G = oil_coefficients(V, F12, F21, A, B, Q1, Q2)

        if np.linalg.det(G) != 0:
            break
        # Otherwise try with another vinegar value

    # Solve for the oil variables and apply T^{-1}
    oil = np.linalg.inv(G) @ msg_vv
    X_oil = GF_q([[oil[i * r + j] for j in range(r)] for i in range(o * l)])
    X_vin = V + T12 @ X_oil

    # Pack the generated signature as bytes
    sig_gf = [X_vin[i, j] for i in range(v * l) for j in range(r)] + list(oil)
    return compress_gf(sig_gf) + salt


################################################################
# Signature verification

def verify(pk, sig_bytes, msg):
    # Verify signature of message

    # Expand signature
    if len(sig_bytes) != (n * l * r + 1) // 2 + 16:
        raise Exception('Verify failed: illegal signature length')
    salt = sig_bytes[-16:]
    gfsig = expand_gf(sig_bytes[:-16])
    # For an odd number of elements the high nibble of the last byte must be zero
    if (n * l * r) % 2 == 1 and sig_bytes[(n * l * r) // 2] & 0xF0:
        raise Exception('Verify failed: illegal signature encoding')
    U = GF_q([[gfsig[i * r + j] for j in range(r)] for i in range(n * l)])

    # Expand public key
    num_p22 = m1 * o**2 * l**2
    if len(pk) != 16 + (num_p22 + 1) // 2:
        raise Exception('Verify failed: illegal public key length')
    if num_p22 % 2 == 1 and pk[16 + num_p22 // 2] & 0xF0:
        raise Exception('Verify failed: illegal public key encoding')
    P11, P12, P21 = expand_public(pk[:16])
    P22 = expand_p22(pk[16:])
    P = [GF_q(np.block([[P11[mi], P12[mi]], [P21[mi], P22[mi]]])) for mi in range(m1)]
    A, B, q1, q2, _, _ = gen_ABQ()

    # Evaluate the public map and check against the message hash
    sig_hash = eval_whipped_map(U, P, n, A, B, q1, q2)
    msg_hash = hash_combined(msg, hash_pk(pk), salt)

    if msg_hash != sig_hash:
        raise Exception('Verify failed: hash mismatch')


################################################################

# Generate KATs
entropy_input = bytearray(48)
for i in range(48):
    entropy_input[i] = i
drbg = nistrng.rng(entropy_input)

m2 = r * l * o
if num == 100:
    print('#', name)
else:
    print('#', name, v, o, q, l, r, m1, m2, 'AES' if aes else 'SHAKE', n_alpha)
print()

for count in range(num):
    seed = drbg.random_bytes(48)
    srbdg = nistrng.rng(seed)

    keygen_seed = srbdg.random_bytes(48)
    mlen = 33 * (count + 1)
    msg = drbg.random_bytes(mlen)

    try:
        # Keygen
        sk, pk = genkeys(keygen_seed)

        print('count =', count)
        print('seed =', seed.hex().upper())
        print('mlen =', mlen)
        print('msg =', msg.hex().upper())
        print('pk =', pk.hex().upper())
        print('sk =', sk.hex().upper())

        # Sign
        sig = sign(sk, msg, srbdg)
        sm = sig + msg

        print('smlen =', len(sm))
        print('sm =', sm.hex().upper())
        print()
        sys.stdout.flush()

        # Verify
        verify(pk, sig, msg)

    except Exception:
        traceback.print_exc()
        quit()
