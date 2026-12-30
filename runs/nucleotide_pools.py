"""One set of cytosolic handles for the NTP clients and their own production.

Declare the amounts independently of protein synthesis to avoid importing
an enzyme's expression pathway while constructing its own coding message.
The original modules still define initial amounts, allocation and reactions.
"""

from cellmodel import U
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


atp_c = cell.stock(cytosol, "atp", U)
ctp = cell.stock(cytosol, "ctp", U)
gtp = cell.stock(cytosol, "gtp", U)
utp = cell.stock(cytosol, "utp", U)
ppi = cell.stock(cytosol, "pyrophosphate", U)
