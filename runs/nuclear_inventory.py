"""Nuclear stocks shared by the original and extended teaching scenarios."""

from cellmodel import Cell, U


cell = Cell("cell", source="SC01, one hypothetical inventory in abstract units")
nucleus = cell.subject("nucleus", "compartment")

# R03-A-069-Q92800 and R03-C-069-Q92800 refer to the same free EZH1 here.
# Q92800 rows 587893 and 587866 support membership and activity respectively.
free1 = cell.stock(nucleus, "free_ezh1", U)
free2 = cell.stock(nucleus, "free_ezh2", U)
shared = cell.stock(nucleus, "common_partner_sets", U)
specific1 = cell.stock(nucleus, "free_Q9Y483", U)
specific2 = cell.stock(nucleus, "free_Q5T6S3", U)
bound1 = cell.stock(nucleus, "ezh1_prc2", U)
bound2 = cell.stock(nucleus, "ezh2_prc2", U)
unmarked = cell.stock(nucleus, "h3k27_unmarked", U)
marked = cell.stock(nucleus, "h3k27_methylated", U)

# Preserve the original nine-stock declaration for the SC01 controls.
sc01_inventory = cell.describe()

# The H3 pools describe mutually exclusive site states.
acetylated = cell.stock(nucleus, "h3k27_acetylated", U)
brd4_bound = cell.stock(nucleus, "brd4_recruited", U)
h2a = cell.stock(nucleus, "h2ak119_free", U)
h2aub = cell.stock(nucleus, "h2ak119_ub", U)
nurd = cell.stock(nucleus, "nurd", U)
