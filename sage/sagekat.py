# SPDX-License-Identifier: MIT
#
# Generate response KAT digest from SageMath SNOVA
#
# Copyright (c) 2026 SNOVA TEAM

import os
import subprocess
import sys
import threading

from hashlib import shake_256


recommended = [
    'SNOVA_I_K',
    'SNOVA_I_B',
    'SNOVA_I_S',

    'SNOVA_III_K',
    'SNOVA_III_B',
    'SNOVA_III_S',

    'SNOVA_V_K',
    'SNOVA_V_B',
    'SNOVA_V_S',
]

sage_dir = os.path.dirname(os.path.abspath(__file__))


def gen_kat(pname, aes):
    name = pname + '_AES' if aes else pname

    # Run and print digest
    result = subprocess.run(['sage', 'snova.sage', name, '100'], capture_output=True, text=True, cwd=sage_dir)
    digest = shake_256(result.stdout.encode()).digest(24).hex()
    print(f'{name}.rsp  {digest}')
    if result.returncode != 0 or result.stderr:
        print(f'Error {name}: {result.stderr.strip()}')
    sys.stdout.flush()


if len(sys.argv) == 2 and sys.argv[1] == 'multi':

    # Run processes in parallel
    thrds = []
    for item in recommended:
        for aes in [True, False]:
            thrds.append(threading.Thread(target=gen_kat, args=[item, aes]))
    for thrd in thrds:
        thrd.start()
    for thrd in thrds:
        thrd.join()
else:
    for item in recommended:
        for aes in [True, False]:
            gen_kat(item, aes)
