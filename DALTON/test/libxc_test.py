# Copyright (C) The Dalton Authors. SPDX-License-Identifier: LGPL-2.1-or-later
"""Shared capability checks for the maintained Libxc molecular regressions."""
import os
import re
import sys


def require_derivatives(output, required):
    """Allow optional provider orders locally; enforce them in full-provider CI."""
    policy = os.environ.get('DALTON_LIBXC_REQUIRE_HIGH_ORDER', '0')
    if policy not in ('0', '1'):
        raise RuntimeError('DALTON_LIBXC_REQUIRE_HIGH_ORDER must be 0 or 1')
    order = re.search(r'Functional derivatives: 0-(\d+)', output)
    if order is None:
        raise RuntimeError('Missing libxc derivative capability report')
    available = int(order.group(1))
    if available < required:
        message = (f'Selected libxc provider supplies orders 0-{available}; '
                   f'this test requires derivative order {required}')
        if policy == '1':
            raise RuntimeError(message + ' (required by full-provider CI)')
        print(message)
        sys.exit(77)
