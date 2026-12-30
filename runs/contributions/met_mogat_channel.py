"""MOGAT3 shares capacity between successive ER glycerolipid acylations.

Q3SYC2 and Q86VF5, PMID 27184406, GO:0003846 and RHEA:16741.
Q86VF5 and O75907, PMIDs 27184406 and 32433610, GO:0004144 and
RHEA:10868. ER context from PMIDs 14966132 and 27184406 and
Reactome R-HSA-75900. Assume access on the cytosolic ER face.

Use one intestinal 2-monooleoylglycerol cohort shared with GPR119.
An effective reversible partition at 0.05/T per side lumps access
through the surface and ER membranes. Assume equal effective volumes.
Keep the 1-isomer from EPHX2 separate. Assume the added chains come
from oleoyl-CoA. First form a 1,2-diacyl intermediate. Use the common
ER DAG and TAG pools as dioleoyl and trioleoyl in an isolated cohort.
Their identity is unresolved in a mixture. Release one CoA per ester
bond. One net triolein requires one monoester and two oleoyl-CoA.
DAG remains available to phospholipid synthesis. No direct channel
between active sites or copy of a common acyl pool is introduced.

Normalize MOGAT3 acceptor weights by one shared denominator with
assumed monoester and diester scales of 1 and 1 U. At saturating
donor its total flux cannot exceed the larger per-site turnover
times free plus occupied sites. The other two proteins have their
own 1 U acceptor midpoint. Each site has a 1 U donor midpoint.
Use rapid occupancy without tracking bound lipid.

Each optional population counts mature active sites. No synthesis
occurs during this interval. Zero initial amounts of new stocks
indicate unspecified inputs. These rates do not establish expression
or net flux in a particular cell. All turnover choices are in 1/T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l06_gpr119 import lipid as external
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l12_pigg import dag
from runs.contributions.l12_tmem68 import tag
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntestinalEsterification(Component):
    source = (
        "RHEA:16741, RHEA:10868. MOGAT3 uses a common acceptor site. "
        "Assume rapid occupancy and independent acyl donor saturation."
    )
    mogat2: Stock = reads_amount(U)
    mogat3: Stock = reads_amount(U)
    dgat1: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    oleoyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    transport = parameter(0.05 / T, nonnegative=True)
    mono_half = parameter(1 * U, within=(0.001, 1000))
    dag_half = parameter(1 * U, within=(0.001, 1000))
    donor_half = parameter(1 * U, within=(0.001, 1000))
    acceptor_half = parameter(1 * U, within=(0.001, 1000))
    first_two = parameter(1 / T, nonnegative=True)
    first_three = parameter(0.5 / T, nonnegative=True)
    second_three = parameter(0.5 / T, nonnegative=True)
    second_one = parameter(1 / T, nonnegative=True)
    _donor = oleoyl / (donor_half + oleoyl)
    _mono = mono / mono_half
    _dag = dag / dag_half
    _available = mogat3 * _donor / (1 + _mono + _dag)
    enter = flow(source=external, target=mono, rate=transport * external)
    leave = flow(source=mono, target=external, rate=transport * mono)
    make_dag_two = cycle(
        rate=first_two * mogat2 * _donor * mono / (acceptor_half + mono),
        per_cycle=[move(1, mono, dag), move(1, oleoyl, coa)], publish_extent=True,
    )
    make_dag_three = cycle(
        rate=first_three * _available * _mono,
        per_cycle=[move(1, mono, dag), move(1, oleoyl, coa)], publish_extent=True,
    )
    make_tag_three = cycle(
        rate=second_three * _available * _dag,
        per_cycle=[move(1, dag, tag), move(1, oleoyl, coa)], publish_extent=True,
    )
    make_tag_one = cycle(
        rate=second_one * dgat1 * _donor * dag / (acceptor_half + dag),
        per_cycle=[move(1, dag, tag), move(1, oleoyl, coa)], publish_extent=True,
    )


mono = cell.stock(cytosol, "er_2_oleoylglycerol", U)
mogat2 = cell.stock(cytosol, "er_mogat2", U)
mogat3 = cell.stock(cytosol, "er_mogat3", U)
dgat1 = cell.stock(cytosol, "er_dgat1", U)
parts: tuple[Component, ...] = (
    IntestinalEsterification(
        mogat2=mogat2, mogat3=mogat3, dgat1=dgat1, external=external,
        mono=mono, dag=dag, tag=tag, oleoyl=oleoyl, coa=coa,
    ),
    Access(pool=mono).named("met_mogat_channel_mono_access"),
    synthesis(mogat2, 0 * U / T, source="Conditional mature input. No further supply."),
    degradation(mogat2, 0.1 / T, source="Assume effective loss of mature ER activity."),
    synthesis(mogat3, 0 * U / T, source="Conditional mature input. No further supply."),
    degradation(mogat3, 0.1 / T, source="Assume effective loss of mature ER activity."),
    synthesis(dgat1, 0 * U / T, source="Conditional mature input. No further supply."),
    degradation(dgat1, 0.1 / T, source="Assume effective loss of mature ER activity."),
)
start: dict[Stock, Quantity] = {
    mono: 0 * U,
    mogat2: 0 * U,
    mogat3: 0 * U,
    dgat1: 0 * U,
}
