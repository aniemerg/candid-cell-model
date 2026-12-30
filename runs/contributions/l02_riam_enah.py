"""UPB-Q7Z5R6-Q8N8S7. RIAM (APBB1IP) is a second Ena/VASP ligand at
the membrane, so Rap1-GTP reaches barbed-end growth through it.

PMID 15469846 (human cells, binding assays and knockdown): RIAM is
a Rap1-GTP-interacting adaptor with a RA-like domain, a PH domain
and proline-rich motifs; it also binds profilin and Ena/VASP
proteins. Raising RIAM gives spreading and lamellipodia that need
actin polymerization, lowering it reduces polymerized actin, and
RIAM knockdown displaces Rap1-GTP from the plasma membrane. PMID
18158903, already used by l01_enah, is the competing Mena EVH1
ligand work this arm belongs to.

Coded here: one membrane-competent RIAM pairs with one Rap1-GTP of
l05_rap1b, and the pair recruits one Mena EVH1 unit from the pool
l12_tes owns and shares, then holds a vacant barbed end and extends
it with ACTB monomers, as lamellipodin does in l01_enah. So RIAM and
lamellipodin compete for one Mena pool, a Mena on RIAM is away from
testin and vinculin capture, and Rap1-GTP held in a pair is absent
from talin engagement in l05_rap1b and from its own hydrolysis
until the pair comes apart. That protection is assumed.

PMID 23389036 is the talin R2R3 arm, where RIAM and vinculin binding
are mutually exclusive. It is not coded: talin here is engaged
directly by Rap1-GTP in l05_rap1b, and inserting RIAM between them
would rewrite that route. The RIAM:talin contact is unknown here,
not zero. Profilin stays buffered, as in every barbed-end route, so
the reported profilin binding changes no rate. Lamellipodia and
spreading are not stocks. Hepatocyte RIAM 2.01e4 copies per cell
(PMID 35579278, EV2 Tab3 row 6827) is a whole-cell total for a cell
type without this adhesion route and sets no U. RIAM is absent by
default, as are Rap1-GTP and Mena.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l05_rap1b import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fmnl2_end import BarbedGrowth, vacant, filament, actb_protein
from runs.contributions.l12_tes import mena
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RapRiamPair(SkaPairing):
    source = (
        "PMID 15469846 Rap1-GTP binding through the RA-like domain. "
        "Assume one RIAM per membrane Rap1-GTP, 1/(U T) encounter and "
        "the 2 T residence l05_rap1b assumes for its own Rap1 contacts. "
        "No affinity reported. Lipid binding by the PH domain is "
        "absorbed into membrane competence."
    )


class RiamMena(BarbedGrowth):
    source = (
        "PMID 15469846 Ena/VASP binding and the loss of polymerized "
        "actin without RIAM. Borrow the lamellipodin arm of l01_enah "
        "unchanged: 1/(U T) EVH1 capture, 2 T release, 4 T end "
        "residence and 1/(U T) elongation with profilin and "
        "nucleotide permissive. One EVH1 unit per pair."
    )


riam, pair, recruited, growing = states = tuple(cell.stock(cytosol, name, U) for name in (
    "membrane_apbb1ip", "rap1b_gtp_apbb1ip", "rap1b_gtp_apbb1ip_mena",
    "rap1b_gtp_apbb1ip_mena_terminal_actb",
))
parts: tuple[Component, ...] = (
    Access(pool=riam).named("l02_riam_membrane_access"),
    Access(pool=recruited).named("l02_riam_mena_access"),
    RapRiamPair(first=active, second=riam, pair=pair).named("l02_riam_rap1b_pairing"),
    RiamMena(free=mena, switch=pair, recruited=recruited, end=vacant, polymer=filament,
             growing=growing, monomer=actb_protein).named("l02_riam_mena_growth"),
    synthesis(riam, 0 * U / T, source="Conditional membrane-competent RIAM. Assumed."),
    degradation(riam, 0.1 / T, source="Borrow the exposed RAP1B lifetime of 10 T."),
)
# Pair holds one Rap1-GTP and one RIAM; recruited and growing also hold
# one Mena, and growing one end and one terminal ACTB. Vary RIAM at
# matched lamellipodin and compare recruited Mena on either adaptor.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(pair))
