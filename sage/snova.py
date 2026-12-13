# SPDX-License-Identifier: MIT
#
# SNOVA implementation in Python
#
# Requires numpy and galois: pip install numpy galois
#
# Copyright (c) 2026 SNOVA TEAM

import galois
from hashlib import shake_128, shake_256
import nistrng
import numpy as np
import traceback


################################################################

# SNOVA parameters

v = 27
o = 5
q = 16
l = 4
r = l
m1 = 5
aes = False

################################################################

n = v + o
n_alpha = l * r + 2 * r
HASH_PK = l > 2

GF_q = galois.GF(16)

# Create the S matrix
S = [[(8 - (i + j)) for i in range(l)] for j in range(l)]
if l == 5:
    S[4][4] = 9
S = GF_q(S)

S_power = [GF_q([[1 if i == j else 0 for i in range(l)] for j in range(l)])]
for i in range(1, l):
    S_power.append(S_power[i - 1] @ S)


# Utils

def zeromatrix(a, b):
    return GF_q([[0 for i in range(b)] for i in range(a)])


def otimes(A, n_o):
    I = [[1 if i == j else 0 for i in range(n_o)] for j in range(n_o)]
    return np.kron(GF_q(I), A)


def expand_gf(data):
    # Convert bytes to elements of $\mathbb{F}_{q}$
    res = []
    idx = 0
    while idx < len(data):
        res.append(data[idx] % 16)
        res.append(data[idx] // 16)
        idx += 1
    return GF_q(res)


def compress_gf(data):
    # Convert elements of $\mathbb{F}_{q}$ to bytes
    res = []
    idx = 0
    while idx < len(data):
        sum = int(data[idx])
        idx += 1
        if idx < len(data):
            sum += 16 * int(data[idx])
        idx += 1
        res.append(sum)
    return bytes(res)


def hash_combined(msg, pk_seed, salt):
    # Get message hash in $\mathbb{F}_{q}$
    res = shake_256(pk_seed + shake_256(msg).digest(64) + salt).digest((o * l * r + 1) // 2)
    msg_hash = expand_gf(res)

    # Reorder, necessary to be compliant to KATs from Round 3 C-Reference
    msg_hash = [msg_hash[mi * l * r + j1 * l + i1] for mi in range(o) for i1 in range(l) for j1 in range(r)]

    return msg_hash


def snova_xof(seed):
    # $\texttt{SNOVA{\_}SHAKE}$ public key expansion
    num_pub_bytes = (m1 * (v * v + 2 * v * o) * l**2 + 1) // 2

    if aes:
        return nistrng.aesctr(seed, num_pub_bytes)
    else:
        # snova_shake
        blocks = (num_pub_bytes + 167) // 168
        res = bytearray()
        for i in range(blocks):
            blockseed = bytearray(seed)
            for j in range(8):
                blockseed.append((i >> (8 * j)) % 256)
            res += shake_128(blockseed).digest(168)
        return bytes(res[:num_pub_bytes])


def expand_T12(seed):
    # Generate the secret map $T_{12}$

    def gen_a_FqS(coefs):
        # Generate elements of $\mathbb{F}_{q}[S]$
        F = zeromatrix(l, l)
        for i in range(l):
            F += np.multiply(S_power[i], GF_q(coefs[i]))
        return F

    sk_data = shake_256(seed).digest((o * v * l + 1) // 2)
    coef = expand_gf(sk_data)
    T12 = [gen_a_FqS(coef[l * i:]) for i in range(o * v)]

    # Convert to a single matrix
    T12m = zeromatrix(v * l, o * l)
    for ni in range(v):
        for nj in range(o):
            for i1 in range(l):
                for j1 in range(l):
                    T12m[ni * l + i1, nj * l + j1] = T12[ni * o + nj][i1, j1]
    return T12m


def expand_public(seed):
    # Generate the random part of public key for $q=16$
    bindata = snova_xof(seed)
    data = expand_gf(bindata)

    n_1 = v**2 * l**2
    n_2 = v * o * l**2
    n_12 = m1 * v * l * v * l
    n_21 = m1 * n * l * v * l

    P11 = [GF_q([[data[mi * n_1 + (((i1 // l) * v + (j1 // l)) * l + (i1 % l)) * l + (j1 % l)]
                  for j1 in range(v * l)] for i1 in range(v * l)]) for mi in range(m1)]

    P12 = [GF_q([[data[n_12 + mi * n_2 + (((i1 // l) * o + (j1 // l)) * l + (i1 % l)) * l + (j1 % l)]
                  for j1 in range(o * l)] for i1 in range(v * l)]) for mi in range(m1)]

    P21 = [GF_q([[data[n_21 + mi * n_2 + (((i1 // l) * v + (j1 // l)) * l + (i1 % l)) * l + (j1 % l)]
                  for j1 in range(v * l)] for i1 in range(o * l)]) for mi in range(m1)]

    return P11, P12, P21


def compress_p22(pub22):
    # Pack the generated public key as bytes
    return compress_gf([pub22[mi][ni * l + i1, nj * l + j1] for mi in range(m1) for ni in range(o) for nj in range(o) for i1 in range(l) for j1 in range(l)])


def expand_p22(p22bytes):
    # Expand public key
    data = expand_gf(p22bytes)

    n_1 = o**2 * l**2
    P22 = [GF_q([[data[mi * n_1 + (((i1 // l) * o + (j1 // l)) * l + (i1 % l)) * l + (j1 % l)]
                  for j1 in range(o * l)] for i1 in range(o * l)]) for mi in range(m1)]
    return P22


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
            if f1 == q:
                raise Exception('f1 == q')
        return M

    NUM_ABQ = o * n_alpha * (r * (r + l) + 2 * l)
    seed = b'SNOVA_ABQ'
    abqbytes = shake_256(seed).digest(NUM_ABQ)
    abqdata = expand_gf(abqbytes)

    A = [create_AB(abqdata[i * r**2:], r, r) for i in range(o * n_alpha)]
    B = [create_AB(abqdata[o * n_alpha * r**2 + i * l * r:], r, l) for i in range(o * n_alpha)]
    q1 = [GF_q(abqdata[o * n_alpha * r * (r + l) + i * l:]) for i in range(o * n_alpha)]
    q2 = [GF_q(abqdata[o * n_alpha * r * (r + l) + o * n_alpha * l + i * l:]) for i in range(o * n_alpha)]

    return A, B, q1, q2

################################################################


def genkeys(seed):
    # Generate keypair from seed

    sk_seed = seed[16:]
    T12 = expand_T12(sk_seed)

    pk_seed = seed[:16]
    P11, P12, P21 = expand_public(pk_seed)

    P22 = [-(T12.T @ (P11[mi] @ T12 + P12[mi]) + P21[mi] @ T12) for mi in range(m1)]

    pk = pk_seed + compress_p22(P22)
    if HASH_PK:
        return seed + shake_256(pk).digest(48), pk
    else:
        return seed, pk


def sign(sk, msg, salt):
    # Sign message

    sk_seed = sk[16:48]
    T12 = expand_T12(sk_seed)

    pk_seed = sk[:16]
    P11, P12, P21 = expand_public(pk_seed)

    # Expand private key
    F12 = []
    F21 = []
    for mi in range(m1):
        F12.append(P11[mi] @ T12 + P12[mi])
        F21.append(T12.T @ P11[mi] + P21[mi])

    A, B, q1, q2 = gen_ABQ()

    Q1 = []
    Q2 = []

    for idx in range(o * n_alpha):
        q1mat = zeromatrix(l, l)
        q2mat = zeromatrix(l, l)
        for ab in range(l):
            q1mat += np.multiply(S_power[ab], GF_q(q1[idx][ab]))
            q2mat += np.multiply(S_power[ab], GF_q(q2[idx][ab]))
        Q1.append(q1mat)
        Q2.append(q2mat)

    msg_hash = hash_combined(msg, sk[48:] if HASH_PK else pk_seed, salt)

    num_sign = 0
    while True:
        num_sign += 1
        if num_sign == 255:
            raise Exception('signing failed')

        # Assign values to vinegar variables
        # Vinegar from sk and salt

        v_state = shake_256(sk_seed + shake_256(msg).digest(64) + salt + num_sign.to_bytes(1))
        vinegar_byte = v_state.digest((v * l * r + 1) // 2)
        vinegar_gf = expand_gf(vinegar_byte)
        vinegar = GF_q([[vinegar_gf[i * r + j] for j in range(r)] for i in range(v * l)])

        # Compute the vinegar part of the central map
        p_vin = [[[vinegar.T @ otimes(S_power[a], v) @ P11[mi] @ otimes(S_power[b], v) @ vinegar
                   for b in range(l)] for a in range(l)] for mi in range(m1)]

        # Apply emulsifier
        F_vv_mat = [zeromatrix(r, l) for mi in range(o)]
        for mi in range(o):
            for alpha in range(n_alpha):
                mia = mi * n_alpha + alpha
                mi_prime = (mi + alpha) % m1
                pqq = zeromatrix(r, r)
                for a in range(l):
                    for b in range(l):
                        pqq += np.multiply(GF_q(q1[mia][a]) * GF_q(q2[mia][b]), p_vin[mi_prime][a][b])
                F_vv_mat[mi] += A[mia] @ pqq @ B[mia]
        F_vv = [F_vv_mat[mi][i1][j1] for mi in range(o) for j1 in range(l) for i1 in range(r)]

        # Get msg vinegar part
        msg_vv = GF_q([msg_hash[idx] - F_vv[idx] for idx in range(o * l * r)])

        # Compute the coefficient matrix of the oil variable
        # compute the coefficients of Xo and put into gauss matrix
        gauss = zeromatrix(o * l * r, o * l * r)
        for mi in range(o):
            for alpha in range(n_alpha):
                mia = mi * n_alpha + alpha
                mi_prime = (mi + alpha) % m1

                H_1 = otimes(Q1[mia], o) @ F21[mi_prime] @ otimes(Q2[mia], v) @ vinegar @ B[mia]
                H_2 = A[mia] @ vinegar.T @ otimes(Q1[mia], v) @ F12[mi_prime] @ otimes(Q2[mia], o)

                for i0 in range(o):
                    for i1 in range(l):
                        for i2 in range(r):
                            for j1 in range(l):
                                for j2 in range(r):
                                    val = H_1[i0 * l + j1, i1] * A[mia][i2, j2] \
                                        + H_2[i2, i0 * l + j1] * B[mia][j2, i1]
                                    gauss[mi * l * r + i1 * r + i2, i0 * l * r + j1 * r + j2] += GF_q(val)

        if np.linalg.det(gauss) == 0:
            # print('Try with another vinegar value', num_sign)
            continue

        solution = np.linalg.inv(gauss) @ msg_vv

        sol_mat = GF_q([[solution[i1 * r + j1] for j1 in range(r)] for i1 in range(o * l)])
        vinegar += T12 @ sol_mat
        sig_gf = [vinegar[mi * l + i1, j1] for mi in range(v) for i1 in range(l) for j1 in range(r)]
        sig_gf += list(solution)

        break

    return compress_gf(sig_gf) + salt


def verify(pk, sig_bytes, msg):
    # Verify signature of message

    # Decode sig
    salt = sig_bytes[-16:]
    gfsig = expand_gf(sig_bytes[:-16])
    if len(gfsig) < n * l * r:
        raise Exception('Verify failed.')
    sig = GF_q([[gfsig[i * r + j] for j in range(r)] for i in range(n * l)])

    # Expand pubkey
    pk_seed = pk[:16]
    P11, P12, P21 = expand_public(pk_seed)
    P22 = expand_p22(pk[16:])
    P = [GF_q(np.block([[P11[mi], P12[mi]], [P21[mi], P22[mi]]])) for mi in range(m1)]
    A, B, q1, q2 = gen_ABQ()

    # Whip-up signature
    p_sig = [[[sig.T @ otimes(S_power[a], n) @ P[mi] @ otimes(S_power[b], n) @ sig
               for b in range(l)] for a in range(l)] for mi in range(m1)]

    # Apply emulsifier
    temp = [zeromatrix(r, l) for mi in range(o)]
    for mi in range(o):
        for alpha in range(n_alpha):
            mia = mi * n_alpha + alpha
            mi_prime = (mi + alpha) % m1
            pqq = zeromatrix(r, r)
            for a in range(l):
                for b in range(l):
                    pqq += np.multiply(GF_q(q1[mia][a]) * GF_q(q2[mia][b]), p_sig[mi_prime][a][b])
            temp[mi] += A[mia] @ pqq @ B[mia]
    sig_hash = [temp[mi][i1][j1] for mi in range(o) for j1 in range(l) for i1 in range(r)]

    # Check against expected hash
    msg_hash = hash_combined(msg, shake_256(pk).digest(48) if HASH_PK else pk_seed, salt)

    if msg_hash != sig_hash:
        raise Exception('Verify failed')


################################################################

# Generate KATs
entropy_input = bytearray(48)
for i in range(48):
    entropy_input[i] = i
drbg = nistrng.rng(entropy_input)

m2 = r * l * o
print('# SNOVA', v, o, q, l, r, m1, m2, 'AES' if aes else 'SHAKE', n_alpha)
print()

for count in range(1):
    seed = drbg.random_bytes(48)
    srbdg = nistrng.rng(seed)

    keygen_seed = srbdg.random_bytes(48)
    salt = srbdg.random_bytes(16)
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
        sig = sign(sk, msg, salt)
        sm = sig + msg

        print('smlen =', len(sm))
        print('sm =', sm.hex().upper())
        print()

        # Verify
        verify(pk, sig, msg)

    except Exception as exc:
        traceback.print_exc()
        quit()
