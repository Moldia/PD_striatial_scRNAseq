import liana, scanpy, importlib.metadata as md
print(liana.__version__, scanpy.__version__)
from liana.resource import select_resource
r = select_resource('consensus'); print(r.shape); print(r.head(3))
import anndata; print(anndata.__version__)
for p in ['decoupler', 'pydeseq2', 'gseapy', 'statsmodels', 'matplotlib', 'seaborn', 'numba']:
    try: print(p, md.version(p))
    except Exception as e: print(p, 'no')
import inspect
from liana.method import rank_aggregate
print(inspect.signature(rank_aggregate.__call__))
