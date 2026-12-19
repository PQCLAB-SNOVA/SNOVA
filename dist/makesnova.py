# SPDX-License-Identifier: MIT
#
# Script to create the recommended SNOVA instances
#
# Copyright (c) 2026 SNOVA TEAM

import os
import shutil

# name, v, o, q, l, r, m1
recommended = [
    ['SNOVA_I_K', 29, 3, 16, 4, 8, 5],
    ['SNOVA_I_B', 27, 4, 16, 4, 6, 5],
    ['SNOVA_I_S', 27, 5, 16, 4, 4, 5],

    ['SNOVA_III_K', 38, 4, 16, 4, 8, 7],
    ['SNOVA_III_B', 38, 5, 16, 4, 6, 7],
    ['SNOVA_III_S', 38, 6, 16, 4, 5, 7],

    ['SNOVA_V_K', 40, 4, 16, 5, 8, 6],
    ['SNOVA_V_B', 40, 5, 16, 5, 6, 6],
    ['SNOVA_V_S', 40, 6, 16, 5, 5, 6],
]

gen_sources = [
    'LICENSE',
    'PQCgenKAT_sign.c',
    'aes.c',
    'api.h',
    'keccak_opt64.h',
    'rng.c',
    'rng.h',
    'sign.c',
    'snova.h',
    'speed.c',
    'stack.c',
    'symmetric.h',
]

# target: (snova source, SNOVA_OPT, symmetric source or None)
targets = {
    'ref': ('snova_ref', 0, 'symmetric_ref'),
    'opt': ('snova_opt', 10, 'symmetric'),
    'neon': ('snova_neon', 11, 'symmetric'),
    'avx2': ('snova_avx2', 20, 'symmetric_avx2'),
    'gfni': ('snova_gfni', 21, 'symmetric_avx2'),
    'mem': ('snova_memopt', 5, 'symmetric'),
    'tiny': ('snova_tinymem', 5, None),  # tinymem includes keccak directly
}

source_dir = '../src/'

with open('Makefile.ref') as f:
    makefile_ref = f.read()

# The NEON instances use their own Makefile, for 64-bit ARM
with open('Makefile.arm') as f:
    makefile_arm = f.read()


def copy_sources(files, dirname):
    # All files go into a single directory: drop the subdirectories, also from the includes
    for file in files:
        target = dirname + os.path.basename(file)
        if file.endswith(('.c', '.h')):
            with open(source_dir + file, newline='') as f:
                data = f.read()
            with open(target, 'w', newline='') as f:
                f.write(data)
        else:
            shutil.copyfile(source_dir + file, target)


def instance_names():
    for paramset in recommended:
        for aes in [False, True]:
            yield paramset, aes, paramset[0] + ('_AES' if aes else '')


def write_top_makefile(target):
    names = [name for _, _, name in instance_names()]
    with open(target + '/Makefile', 'w') as mf:
        mf.write('MAKEFLAGS += --no-print-directory\n\nall: kat\n\ndigest:\n\t@sh digests.sh\n\n')
        for rule, prefix in [('kat', ''), ('speed', '@'), ('stack', '@'), ('clean', '')]:
            mf.write(f'\n{rule}:\n')
            for name in names:
                mf.write(f'\t{prefix}make -C {name} {rule}\n')


def write_instance(target, paramset, aes, name):
    pname, v, o, q, l, r, m1 = paramset
    snova_src, opt, sym_src = targets[target]
    dirname = f'{target}/{name}/'
    os.makedirs(dirname)

    sources = gen_sources + [snova_src + '.c']
    if sym_src:
        sources.append(sym_src + '.c')
    if target != 'ref':
        sources += ['keccak_avx2.h', 'keccak_avx512.h']
    if target in ['opt', 'mem', 'tiny']:
        sources += ['abq_snova.h', f'abq/abq_{pname.lower()}.h']
    if target in ['opt', 'neon', 'avx2', 'gfni']:
        # Precomputed tables, see gen_abq.c. NEON uses the tables of AVX2.
        tab = 'avx2' if target == 'neon' else target
        sources += [f'abq/abq_{tab}.h', f'abq/abq_{tab}_{pname.lower()[6:]}.h']
    copy_sources(sources, dirname)

    if target == 'neon':
        data = makefile_arm
    else:
        data = makefile_ref.replace('snova_ref', snova_src)
        data = data.replace('-DSNOVA_OPT=0', f'-DSNOVA_OPT={opt}')
        if sym_src:
            data = data.replace('symmetric_ref.o', sym_src + '.o')
        else:
            data = data.replace('./build/symmetric_ref.o', '')
    with open(dirname + 'Makefile', 'w') as f:
        f.write(data)

    with open(dirname + 'snova_params.h', 'w') as sp:
        sp.write(f'#define SNOVA_NAME {name}\n')
        for key, val in [('v', v), ('o', o), ('q', q), ('l', l), ('r', r), ('m1', m1)]:
            sp.write(f'#define SNOVA_{key} {val}\n')
        if aes:
            sp.write('#define AESCTR\n')


for target in targets:
    shutil.rmtree(target, ignore_errors=True)
    os.makedirs(target)
    shutil.copyfile('digests.sh', target + '/digests.sh')
    write_top_makefile(target)
    for paramset, aes, name in instance_names():
        write_instance(target, paramset, aes, name)
