"""O75190. How does finite K18 handling affect HSPA8 availability?

PMID 10954706 reports direct human MRJ binding to K18, association
with Hsp/c70 and K8/18 filament localization. Select cytosolic
DNAJB6b and HSPA8. Model the portion requiring assistance before
heterodimer formation, without assigning obligatory dependence to
all K18. One encounter is assumed sufficient for this selected
cohort. Stop at a K8:K18 pair before filament assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KeratinPresentation(Component):
    source = (
        "Count effective DNAJB6 client sites. Assume Hikeshi unit "
        "encounter scales, one stimulated ATP hydrolysis per capture, "
        "1 T ADP dwell with nucleotide exchange partners implicit. "
        "Use 2/T shared access with retirement. Buffer water."
    )
    helper: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    stimulation = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(helper, capacity=limit * helper, grant=proportional)
    present = cycle(rate=binding * helper * client, per_cycle=[move(1, client, pair), spend(1, helper)])
    capture = cycle(rate=stimulation * chaperone * pair * atp,
                    per_cycle=[move(1, pair, engaged), spend(1, chaperone), spend(1, atp),
                               form(1, helper), form(1, pi)], publish_extent=True)
    release = cycle(rate=exchange * engaged,
                    per_cycle=[move(1, engaged, ready), form(1, chaperone), form(1, adp)])
    join = cycle(rate=assembly * ready * partner,
                 per_cycle=[move(1, ready, dimer), spend(1, partner)], publish_extent=True)


helper, client, pair, engaged, ready, partner, dimer = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "dnajb6b_sites", "krt18_pending", "dnajb6b_krt18", "hspa8_adp_krt18",
        "krt18_ready", "krt8_ready", "krt8_krt18_dimer",
    )
)
parts: tuple[Component, ...] = (
    KeratinPresentation(helper=helper, client=client, pair=pair, chaperone=hspa8,
                        engaged=engaged, ready=ready, partner=partner, dimer=dimer,
                        atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0 * U / T, source="Optional epithelial DNAJB6b pulse."),
    degradation(helper, 0.05 / T, source="Borrow DNAJB1 20 T free lifetime."),
)
# At fixed K18 vary K8 and DNAJB6b separately. Compare Hikeshi
# capture and dimer yield. Engaged retains HSPA8, K18 and one ADP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
