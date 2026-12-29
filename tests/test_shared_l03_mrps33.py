"""Hold MRPS10 message fixed during a finite MRPS33 precursor pulse."""

import pytest

from cellmodel import U
from runs import shared_cell as sc
from runs.contributions import l03_mrps10 as m, l03_mrps33 as partner
from tests.test_shared_cell import amount, settled


def test_mrps33_limits_joint_assembly_and_peptide_output() -> None:
    plan = sc.expanded.changing({m.message: 1 * U}, label="One MRPS10 message unit")
    full = settled(plan)
    limited = settled(plan.changing({partner.precursor: 0.2 * U}, label="Less MRPS33"))
    assert 0 < amount(limited, m.peptide, 4) < amount(full, m.peptide, 4)
    assert amount(limited, m.imported, 4) > amount(full, m.imported, 4) > 0
    for result, supplied in ((limited, 0.2), (full, 1)):
        for t in (0, 1, 2, 4):
            free = amount(result, partner.imported, t) + amount(result, partner.precursor, t)
            bound = amount(result, m.small, t)
            assert free + bound == pytest.approx(supplied)
            assert bound + amount(result, m.scaffold, t) == pytest.approx(1)
            assert amount(result, m.material, t) + amount(result, m.peptide, t) == pytest.approx(2)
