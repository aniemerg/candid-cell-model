"""PKA licenses PHF2–ARID5B for nuclear H3K9me2 removal.

R-HSA-5661115, PMID 21532585 and Q14865. Model a pulse of PHF2
one phosphate short of activation, with rapid nuclear access by the
after that transfer. Assume accessible target nucleosomes sample
bulk me2. No transcriptional outcome inferred.

At matched PHF2, ARID5B and me2 compare low and supplied cAMP.
Follow free PKA, partner activation and G9a probe recruitment.
One ATP becomes ADP per activated PHF2. Each methyl loss, including
the ARID5B step, requires O2 and 2-oxoglutarate and yields succinate,
CO2 and formaldehyde. Bound PHF2 species keep their phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l02_kdm3a import me1, me2
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kdm2a_cpg import IslandOxidation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus


class Phf2Priming(Component):
    source = "PMID 21532585. Assume 1/T phosphorylation at unit PKA and ATP, with buffered Mg."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=k * enzyme * substrate * atp,
                  per_cycle=[move(1, substrate, primed), move(1, atp, adp)], publish_extent=True)


class AridContact(NucleosomeContact):
    source = "PMID 21532585. Assume 1/(U T) capture with 2 T dwell before activation."


class AridProcessing(Component):
    source = "Q14865. Assume 0.5/T intracomplex turnover with 1 U half-scales and buffered Fe(II)."
    paired: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    convert = cycle(rate=activity * paired * keto / (1 * U + keto) * oxygen / (1 * U + oxygen),
                    per_cycle=[move(1, paired, mature), move(1, keto, succinate), spend(1, oxygen),
                               form(1, gas), form(1, released)], publish_extent=True)


class Phf2Removal(IslandOxidation):
    source = "PMID 21532585. Borrow KDM2A 0.5/T and 1 U half-scales for promoter turnover."


phf2, primed, arid, paired, mature, released = (
    cell.stock(nucleus, key, U) for key in (
        "phf2_pending_pka", "phf2_pka", "arid5b_k336me1", "phf2_p_arid5b_me1",
        "phf2_p_arid5b_active", "phf2_formaldehyde",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (phf2, primed, arid, paired, mature, released)}
parts: tuple[Component, ...] = (
    Phf2Priming(enzyme=pka, substrate=phf2, primed=primed, atp=atp_c, adp=adp_c),
    AridContact(reader=primed, free=arid, bound=paired),
    AridProcessing(paired=paired, mature=mature, keto=carbon.keto, oxygen=oxygen,
                   succinate=carbon.succinate, gas=carbon.gas, released=released),
    Phf2Removal(bound=mature, di=me2, mono=me1, keto=carbon.keto, oxygen=oxygen,
                succinate=carbon.succinate, gas=carbon.gas, carbon=released),
    *(RemodelerAccess(pool=s).named(f"phf2_access_{i}") for i, s in enumerate((phf2, primed, paired))),
    pt.synthesis(phf2, 0 * U / T, source="Conditional nuclear PHF2 pulse."),
    *(pt.degradation(s, 0.25 / T, source="Borrow KDM3A 4 T lifetime for free PHF2 forms.")
      for s in (phf2, primed)),
)
