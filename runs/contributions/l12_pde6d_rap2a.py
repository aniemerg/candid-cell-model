"""UPB-O43924-P10114. PDE6D lifts farnesylated RAP2A off the membrane.

PMID 11980706 (Nancy et al. 2002, J Biol Chem 277:15076; two-hybrid,
binding assays and transfected cells). The delta subunit binds prenylated
Ras and Rap proteins whatever their nucleotide and lowers their
membrane association. PMID 22002721 (Chandra et al. 2011, Nat Cell
Biol; mammalian cells) shows the same carrier solubilizing farnesylated
Ras family proteins and sustaining their membrane distribution.
PMID 23698361 is an inhibitor study and is not used.

RAP2A carries a farnesyl group. One PDE6D of l01_pde6d shields one
membrane RAP2A, GDP or GTP, from the SPAR cohort of l01_sipa1l1, and
returns it to the same pool. While soluble, RAP2A is out of reach of
the SPAR GAP, of PDZ-GEF1 reloading in l06_rap2a and of membrane
effectors. The carrier it holds is not available for INPP5E delivery
to the cilium, RHEB, RAB13 or RAB28.

Compare RAP2A-GTP at the membrane and ciliary INPP5E delivery as
RAP2A varies at matched carrier. ARL2 or ARL3 assisted unloading at a
distinct membrane is not added for this cargo. Its destination is
unknown here, so release returns it where it came from.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pde6d import carrier
from runs.contributions.l01_sipa1l1 import loaded, reset
from runs.contributions.l01_ska2 import SkaPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RapExtraction(SkaPairing):
    source = (
        "PMID 11980706, qualitative. No affinity was taken from it. "
        "Assumed on the illustrative U, T scale: one carrier per "
        "RAP2A, with the 1/(U T) capture and 2 T soluble residence "
        "l11_pde6d uses for RAB13, equal for GDP and GTP forms as the "
        "record reports no nucleotide preference. No exchange or "
        "hydrolysis in transit. The 0.005/T intrinsic step of "
        "l06_rap2a is neglected over a 2 T residence."
    )


soluble_gdp = cell.stock(cytosol, "pde6d_rap2a_gdp", U)
soluble_gtp = cell.stock(cytosol, "pde6d_rap2a_gtp", U)
parts: tuple[Component, ...] = (
    RapExtraction(first=carrier, second=reset, pair=soluble_gdp).named("l12_pde6d_rap2a_gdp"),
    RapExtraction(first=carrier, second=loaded, pair=soluble_gtp).named("l12_pde6d_rap2a_gtp"),
)
# Both soluble complexes count one carrier and one RAP2A with its bound
# nucleotide. Measured hepatocyte RAP2A (PMID 35579278: 5.97e4 copies per
# cell) is a whole-cell total over all states and sets no amount in U.
start: dict[Stock, Quantity] = {soluble_gdp: 0 * U, soluble_gtp: 0 * U}
