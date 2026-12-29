"""De novo ER carrier pulse at the cytosolic face.

CPX-6701 Description and Complex properties, human structural work
PMC7456142. Count active DHDDS/NUS1 assemblies, not free NUS1. PMC9116609
supports processive human cis-PT extension. Keep the first C20
intermediate enzyme-bound and distinct from all-trans GGPS1 product.
UniProt Q86SQ9 supports C95 and C100. Human-GEM MAR07254 starts at
C20, so add sixteen more IPP for C100 and fifteen for C95. Count
one PPi per IPP including initiation. Pool chain lengths only at
release, counting carrier molecules downstream. Initial
enzyme supply replaces 25% per T, a synthetic turnover on the run scale.
All other rates and starts illustrative. No added precursor at baseline.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l02_glycan as g
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ChainExtension(Component):
    source = "CPX-6701, RHEA:53008. Assume completed chains and implicit Mg. Ignore side products."
    active: Stock = reads_amount(U)
    starter: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.0625 / (U * U * T), nonnegative=True)
    # Prior initiation scale at 16 U IPP. Assume 1 T completion
    # at this supply and equal exit weights, not a measured ratio.
    finish = parameter(0.0625 / (U * T), nonnegative=True)
    long_fraction = parameter(0.5, within=(0, 1))
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    choice = share(growing, capacity=limit * growing, grant=proportional)
    initiate = cycle(
        rate=activity * active * starter * units,
        per_cycle=[move(1, active, growing), spend(1, starter), spend(1, units), form(1, ppi)],
        publish_extent=True,
    )
    extend = cycle(
        rate=finish * growing * units * (1 - long_fraction),
        per_cycle=[move(1, growing, active), spend(15, units), form(1, chain), form(15, ppi)],
        publish_extent=True,
    )
    extend_long = cycle(
        rate=finish * growing * units * long_fraction,
        per_cycle=[move(1, growing, active), spend(16, units), form(1, chain), form(16, ppi)],
        publish_extent=True,
    )


class CarrierProcessing(Component):
    source = (
        "PMC2940322 Fig 5A and PMID 38821050. Resolve dephosphorylation "
        "before DHRSX oxidation. Assume complete hydrolysis to two Pi "
        "at the cytosolic ER face with water buffered. One effective "
        "phosphatase pool, no gene assignment. Preserve 1 T at 1 U. "
        "MAR07263 CTP consumption now occurs only in l10_srd5a3."
    )
    active: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    process = cycle(rate=efficiency * active * chain,
                    per_cycle=[move(1, chain, alcohol), form(2, phosphate)], publish_extent=True)


class Initiation(Component):
    source = (
        "R-HSA-446191. Human DPAGT1 SGC target enabling package "
        "DPAGT1_TEP_datasheet_v5 p5, apparent Km about 20 micromolar "
        "UDP-GlcNAc and 10 micromolar Dol-P in vitro. Use 10 micromolar/U "
        "for each local effective concentration as an assumption. "
        "Approximate independent saturation, 6/T turnover chosen to "
        "match the previous 1 U/T at unit inputs. No minutes to T "
        "conversion. Transfer GlcNAc-1-P and release UMP. Preserve "
        "existing proportional donor allocation."
    )
    active: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    ceiling = parameter(4 * U / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling, grant=proportional)
    activity = parameter(6 / T, nonnegative=True)
    donor_half = parameter(2 * U, within=(0.001, 1000))
    carrier_half = parameter(1 * U, within=(0.001, 1000))
    initiate = cycle(
        rate=activity * active * carrier / (carrier_half + carrier) * donor / (donor_half + donor),
        publish_extent=True,
        per_cycle=[spend(1, carrier), spend(1, donor), form(1, product), form(1, ump)],
    )


dds = cell.stock(cytosol, "er_active_dhdds_nus1", U)
growing = cell.stock(cytosol, "er_dhdds_nus1_cis_c20", U)
fpp = cell.stock(cytosol, "farnesyl_diphosphate", U)
ipp = cell.stock(cytosol, "isopentenyl_diphosphate", U)
ppi = cell.stock(cytosol, "chain_extension_ppi", U)
chain = cell.stock(cytosol, "dehydrodolichyl_diphosphate", U)
polyprenol = cell.stock(cytosol, "er_polyprenol", U)
capacity = cell.stock(cytosol, "er_carrier_processing_capacity", U)
dol_p = cell.stock(cytosol, "dolichyl_phosphate", U)
dpagt1 = cell.stock(cytosol, "er_active_dpagt1", U)
ump = cell.stock(cytosol, "ump", U)

supply = synthesis(dds, 0.25 * U / T, source="Assumed balanced assembly at 1 U.")
loss = degradation(dds, 0.25 / T, source="Assume retirement of unoccupied intact complex.")
extension = ChainExtension(active=dds, growing=growing, starter=fpp, units=ipp, chain=chain, ppi=ppi)
processing = CarrierProcessing(active=capacity, chain=chain, alcohol=polyprenol, phosphate=phosphate_c)
initiation = Initiation(active=dpagt1, carrier=dol_p, donor=g.donor, product=g.lipid, ump=ump)
parts: tuple[Component, ...] = (
    supply, loss, extension, processing, initiation,
    synthesis(capacity, 0.1 * U / T, source="Balanced effective phosphatase arrival at 1 U."),
    degradation(capacity, 0.1 / T, source="Borrow DPAGT1 lifetime."),
    synthesis(dpagt1, 0.1 * U / T, source="Assume ER delivery balances 1 U DPAGT1."),
    degradation(dpagt1, 0.1 / T, source="Borrow 10 T ALG5 lifetime."),
)
start: dict[Stock, Quantity] = {
    growing: 0 * U, dds: 1 * U, capacity: 1 * U, dpagt1: 1 * U, fpp: 0 * U, ipp: 0 * U,
    chain: 0 * U, polyprenol: 0 * U, ppi: 0 * U, dol_p: 0 * U, ump: 0 * U,
}
