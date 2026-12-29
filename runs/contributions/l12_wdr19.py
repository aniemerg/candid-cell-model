"""Cell PII S0092867412015486, Gpr161 ciliary localization requires
TULP3 and IFT-A. Human core structure doi:10.1038/s41422-023-00778-3.
Use l08_ifta WDR19 incorporation into the IFT144/140/122 group. Do
not charge WDR19 again at loading or infer direct receptor contact.
Hepatocyte abundance does not identify ciliary core availability.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_tulp3 import TulpRecruitment, CiliaryDelivery, free, core, localized
from runs.contributions.l12_gpr161 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gpr161Load(TulpRecruitment):
    source = (
        "Borrow SSTR3 1 T unit-input loading and assume one accessible "
        "TULP3 and one IFT-A site per periciliary GPR161. Existing "
        "IFTAP and INPP5E components allocate core and adaptor."
    )


class Gpr161Entry(CiliaryDelivery):
    source = (
        "Use the shared 2 T basal entry delay shortened to 1 T at unit "
        "peripheral IFT-A. Release both partners and allow immediate Gs "
        "exchange or BBSome removal by l12_gpr161."
    )


surface = cell.stock(cytosol, "periciliary_gpr161", U)
loaded = cell.stock(cytosol, "tulp3_ift_a_gpr161", U)
parts: tuple[Component, ...] = (
    Gpr161Load(adaptor=free, core=core, receptor=surface, loaded=loaded),
    Gpr161Entry(peripheral=localized, adaptor=free, core=core, loaded=loaded, inside=receptor),
)
# At fixed surface GPR161 and SSTR3 vary free WDR19 during assembly.
# Count loaded among IFT-A and TULP3 totals. Receptor balance also
# includes signaling, ARL6-bound and recycling forms.
start: dict[Stock, Quantity] = {surface: 0 * U, loaded: 0 * U}
