"""RNA export stocks shared with the gene-specific transcription route.

Keep stock creation independent of the clients. Assembling the NUP62 and
NXF1 pathways can itself require transcription of an upstream protein.
The original modules retain their starts, allocations and transport steps.
"""

from cellmodel import U
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


pair = cell.stock(nucleus, "nxf1_nxt1", U)
channel = cell.stock(cytosol, "ne_nup62_central_channel", U)
REFERENCE_CHANNELS = 1 * U
