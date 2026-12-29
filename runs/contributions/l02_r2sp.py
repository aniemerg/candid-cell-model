"""CPX-6150, inferred double-ring R2SP. PMID 29844425 Fig 7:
liprin-alpha2 expression and CASK recovery increase in PIH1D2-
expressing HeLa cells. Model an assembly-competent client cohort
rather than assigning the 2.3–3.9 fold co-precipitation range to
affinity. Assume one SPAG1:PIH1D2 adaptor per double ring. This
alternative to the single-ring WDR92 platform competes for the
same free adaptor and RUVBL hexamers.

Compare CASK:Mint1 assembly across PIH1D2 inputs with fixed nascent
PPFIA2. Count paired and occupied as six RUVBL1 plus six RUVBL2
each, occupied also holds one client. Count bound in both mature
liprin and CASK. Assume alternative single contacts on free CASK.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_caskin1 import CaskCompetition, cask
from runs.contributions.l02_r2t import DoubleRingR2T, ring
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dnaaf10 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DoubleRingR2SP(DoubleRingR2T):
    source = "Assume R2T double-ring assembly and separation scales, using SPAG1:PIH1D2."


class LiprinMaturation(Component):
    source = (
        "Model one productive stabilization branch. Assume 1 T unit "
        "capture and 2 T residence like WDR92. No specific nucleotide "
        "count known here, energy buffered. Free precursor loss has "
        "assumed 2 T mean, mature product stable for the pulse."
    )
    machine: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * machine * client,
                 per_cycle=[spend(1, machine), move(1, client, occupied)])
    stabilize = cycle(rate=release * occupied,
                      per_cycle=[move(1, occupied, mature), form(1, machine)], publish_extent=True)


paired, client, occupied, mature, bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "r2sp_double_ring", "nascent_ppfia2", "r2sp_ppfia2", "competent_ppfia2", "ppfia2_cask",
))
parts: tuple[Component, ...] = (
    DoubleRingR2SP(hexamer=ring, adaptor=adaptor, assembled=paired),
    Access(pool=paired).named("r2sp_client_access"),
    Access(pool=client).named("ppfia2_survival"),
    LiprinMaturation(machine=paired, client=client, occupied=occupied, mature=mature),
    CaskCompetition(receptor=cask, matrix=mature, bound=bound).named("cask_liprin_alpha2"),
    # CASK here and arriving KIF1A carriers (l01b_ppfia2_kif1a) both draw on competent liprin.
    Access(pool=mature).named("competent_ppfia2_access"),
    synthesis(client, 0 * U/T, source="Optional PPFIA2 pulse."),
    degradation(client, 0.5/T, source=LiprinMaturation.source),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
