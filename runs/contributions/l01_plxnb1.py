"""O43157, PMID 12220504 and doi:10.1016/S0896-6273(02)00750-X.
Use a neuronal SEMA4D contact pulse. Compare CELSR1 recruitment
and DIAPH1 polymer demand at matched PDZ-RhoGEF reserve. Bound
and recruited hold one ligand dimer and receptor pair each. Only
recruited holds one GEF. GTP enters RhoA as GDP is displaced.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import membrane, signal, gtp, gdp
from runs.contributions.l12_celsr1 import reserve
from runs.contributions.l12_dnmbp import TubaRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlexinContact(SkaPairing):
    source = (
        "Assume one SEMA4D dimer per PLXNB1 pair with permissive "
        "co-receptors. Borrow PLXNB3 1 T unit capture and 2 T residence."
    )


class PlexinExchange(TubaRecruitment):
    source = (
        "Assume ligand occupancy licenses productive PDZ-RhoGEF "
        "recruitment and exchange with 1 T unit encounters, 2 T "
        "residence and 2/T allocation as for Tuba. Ligand release "
        "follows GEF departure. Reuse existing RhoA GAP activity."
    )


ligand, receptor, bound, recruited = (
    cell.stock(cytosol, name, U) for name in (
        "contact_sema4d_dimer", "surface_plxnb1_pair", "sema4d_plxnb1", "sema4d_plxnb1_pdzrhogef",
    )
)
parts: tuple[Component, ...] = (
    PlexinContact(first=ligand, second=receptor, pair=bound),
    PlexinExchange(enzyme=reserve, scaffold=bound, recruited=recruited,
                   inactive=membrane, switched=signal, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, receptor, bound, recruited)}
