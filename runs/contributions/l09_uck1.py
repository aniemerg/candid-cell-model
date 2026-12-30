"""Cytosolic salvage can supply the UTP reserve via l02_glycan.

Q9HA47 row 691645 (IDA), PMID 11306702 human recombinant UCKs,
RHEA:16825. Human CMPK1 UniProt P30085, EC 2.7.4.14. In this pulse,
each step moves one pyrimidine and consumes one ATP. The downstream
NDPK reaction consumes the third ATP. Compare UTP reserve with and
without uridine, accounting for other UMP and UDP sources. The reserve
is sequestered and does not yet drive transcription. No inference of
a transcription-rate change from the UTP amount alone.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import udp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SalvageKinase(Component):
    source = (
        "Assume forward transfer at low substrate, buffered Mg and protons, "
        "omitting cytidine competition and feedback. Borrow the l02_glycan "
        "NDPK encounter scale for matched capacity at unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * acceptor * donor,
        per_cycle=[move(1, acceptor, product), move(1, donor, spent)],
        publish_extent=True,
    )


uck1 = cell.stock(cytosol, "active_uck1", U)
cmpk1 = cell.stock(cytosol, "active_cmpk1", U)
uridine = cell.stock(cytosol, "uridine", U)
salvage = SalvageKinase(enzyme=uck1, acceptor=uridine, product=ump,
                        donor=atp_c, spent=adp_c).named("uck1_salvage")
recharge = SalvageKinase(enzyme=cmpk1, acceptor=ump, product=udp,
                         donor=atp_c, spent=adp_c).named("cmpk1_recharge")
parts: tuple[Component, ...] = (
    salvage, recharge,
    *(rule for enzyme in (uck1, cmpk1) for rule in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced unit active stock."),
        degradation(enzyme, 0.05 / T, source="Borrow NDPK illustrative 20 T lifetime."),
    )),
)
# Optional salvage pulse. CMPK1 can already reuse UMP from other sources.
start: dict[Stock, Quantity] = {uck1: 1 * U, cmpk1: 1 * U, uridine: 0 * U}


# CMPK1 (UniProt P30085, RHEA:11600) supplies the cytosol pool read by SalvageKinase.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CMPK1", cmpk1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
