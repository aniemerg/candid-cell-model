"""Optional liver peroxisomal lactate shuttle, Human-GEM MAR04930.

Compare HSD17B4 oxidation with limiting NAD and varied cytosolic
pyruvate at fixed AGXT. Each reduction returns one local NAD and
makes a lactate available for cytosolic LDH. Each membrane passage
moves one proton equivalent with its C3 cargo. No NAD crosses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_hsd17b4 import nad, nadh
from runs.contributions.l03_mct2 import HighAffinitySymport, h_in, lactate, pyruvate
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_agxt import pyruvate as local
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PeroxisomalSymport(HighAffinitySymport):
    source = (
        "PMID 12705896 isolated liver peroxisomal membrane evidence "
        "for MCT1/2 and pyruvate-supported oxidation. Conditional MCT2 "
        "case using surface MCT2 apparent scales 0.025 U pyruvate, "
        "0.5 U lactate and assumed 2/T turnover in equal volumes. "
        "Human organelle abundance and polarity unresolved."
    )


class LocalReduction(Component):
    source = (
        "PMID 25247702 mammalian peroxisomal LDHBx targeting. Use "
        "a reducing pulse with negligible reverse reaction, buffered "
        "chemical protons as for HSD17B4. Assume HSD17B4 unit-input "
        "rate for comparison. Do not infer active tetramers from "
        "readthrough fraction."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    recover = cycle(rate=activity * enzyme * substrate * reduced,
                    per_cycle=[move(1, substrate, product), move(1, reduced, oxidized)],
                    publish_extent=True)


carrier = cell.stock(peroxisome, "active_mct2", U)
enzyme = cell.stock(peroxisome, "active_ldhbx_tetramers", U)
acid = cell.stock(peroxisome, "exchangeable_protons", U)
product = cell.stock(peroxisome, "lactate", U)
parts: tuple[Component, ...] = (
    PeroxisomalSymport(carrier=carrier, hi=acid, ho=h_in, li=product, lo=lactate, pi=local, po=pyruvate),
    LocalReduction(enzyme=enzyme, substrate=local, product=product, reduced=nadh, oxidized=nad),
    Access(pool=acid).named("peroxisomal_proton_access"),
    *(degradation(pool, 0.05 / T, source="Borrow HSD17B4 mean 20 T residence.")
      for pool in (enzyme, carrier)),
)
# Prelocalized cohort only. Shared translation already supplies surface
# MCT2 and cytosolic LDH. Assume symmetric initial proton availability.
start: dict[Stock, Quantity] = {carrier: 0 * U, enzyme: 0 * U, product: 0 * U, acid: 1 * U}
