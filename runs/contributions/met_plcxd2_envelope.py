"""Nuclear PLCXD2 releases inositol 1-phosphate and diacylglycerol.

RHEA:43484 specifies PI cleavage. The enzyme has a nuclear
annotation. Access to a small nuclear envelope lipid cohort is a
hypothesis. Only PI in that cohort can bind PLCXD2. Intact PI and
DAG can exchange laterally with the ER through met_envelope_lipids.
This links PITPNA substrate availability to PLCXD2 and allows the
DAG product to join phospholipid synthesis. No PI(4,5)P2 is cleaved.
Assume the soluble 1D-myo-inositol 1-phosphate reaches the shared
IMPA1 substrate pool rapidly through nuclear pores, distinct from
the 3- and 4-phosphate isomers. The resulting inositol can reenter
PI synthesis through CDIPT.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_impa1 import mono
from runs.contributions.met_envelope_lipids import dag_local as dag
from runs.contributions.met_envelope_lipids import pi_local as lipid
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Conversion43484(Component):
    source = (
        "RHEA:43484. Q0VAA5, PMID 22732399. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bound_43484: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * lipid,
        per_cycle=[move(1, enzyme, bound_43484), spend(1, lipid)],
    )
    release = cycle(
        rate=off * bound_43484,
        per_cycle=[move(1, bound_43484, enzyme), form(1, lipid)],
    )
    convert = cycle(
        rate=turnover * bound_43484,
        per_cycle=[
            move(1, bound_43484, enzyme),
            form(1, dag),
            form(1, mono),
        ],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "envelope_accessible_plcxd2", U)
bound_43484 = cell.stock(nucleus, "plcxd2_envelope_bound_lipid_43484", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_plcxd2_envelope_enzyme_access"),
    Conversion43484(
        enzyme=enzyme, lipid=lipid, dag=dag,
        mono=mono, bound_43484=bound_43484,
    ).named("met_plcxd2_envelope_43484"),
    Access(pool=bound_43484, ceiling=4 / T).named("met_plcxd2_envelope_43484_bound_access"),
)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U,
    bound_43484: 0 * U,
}
