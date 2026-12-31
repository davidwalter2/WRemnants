from pathlib import Path
from compare_upsilon_cos_bins import split_response_diagnostic
import numpy as np
for n in (4,6,8):
    d=Path('.upsilon_barrel')/('phi_folded' if n==4 else f'phi_folded_c{n}')
    check=split_response_diagnostic(d)
    print(n, 'split rho',check['rho_UL_H2'][:,1].round(6), 'H2 errors',check['error_pb'][:,1,3].round(6))
