import pandas as pd
import pytest
from pandas.testing import assert_frame_equal

from pipeline.domain_ranking import rank_snps_within_domain


def sample():
    return pd.DataFrame({
        "SNP": ["rs3", "rs2", "rs1", "rs4", "rs5", "rs6", "rs7", "rs8", "rs9"],
        "PRIMARY_DOMAIN": ["inflammation"] * 5 + ["oxidative_stress"] * 2 + ["genomic_stability", "other"],
        "SNP_PRIORITY_SCORE": [5, 10, 10, None, None, 4, 2, 0, None],
        "CUSTOM": list(range(9)),
    })


def test_ranks_percentiles_sizes_and_preservation():
    source = sample()
    result = rank_snps_within_domain(source)
    indexed = result.set_index("SNP")
    assert indexed.loc[source.SNP, "DOMAIN_RANK"].tolist() == [3, 1, 1, 4, 4, 1, 2, 1, 1]
    assert indexed.loc[source.SNP, "DOMAIN_PERCENTILE"].tolist() == [0.5, 1, 1, 0, 0, 1, 0, 1, 1]
    assert indexed.loc[source.SNP, "DOMAIN_SIZE"].tolist() == [5] * 5 + [2, 2, 1, 1]
    assert len(result) == len(source) == result.SNP.nunique()
    assert_frame_equal(result[source.columns].sort_values("SNP").reset_index(drop=True),
                       source.sort_values("SNP").reset_index(drop=True))
    assert_frame_equal(result, rank_snps_within_domain(source.sample(frac=1, random_state=18)))
    assert result[result.PRIMARY_DOMAIN == "inflammation"].SNP.tolist() == ["rs1", "rs2", "rs3", "rs4", "rs5"]


@pytest.mark.parametrize("scores, ranks, percentiles", [
    ([3, 2, 1], [1, 2, 3], [1, 0.5, 0]),
    ([0, 0, 0], [1, 1, 1], [1, 1, 1]),
    ([None, None], [1, 1], [0, 0]),
    ([3, 1, 1], [1, 2, 2], [1, 0.5, 0.5]),
    (["10", "2", None], [1, 2, 3], [1, 0.5, 0]),
])
def test_edge_distributions(scores, ranks, percentiles):
    frame = pd.DataFrame({"SNP": [f"rs{i}" for i in range(len(scores))],
                          "PRIMARY_DOMAIN": "inflammation", "SNP_PRIORITY_SCORE": scores})
    result = rank_snps_within_domain(frame)
    assert result.DOMAIN_RANK.tolist() == ranks
    assert result.DOMAIN_PERCENTILE.tolist() == percentiles


@pytest.mark.parametrize("column,value", [("SNP", "rs1"), ("SNP", None),
                                           ("PRIMARY_DOMAIN", None), ("PRIMARY_DOMAIN", ""),
                                           ("SNP_PRIORITY_SCORE", float("inf")),
                                           ("SNP_PRIORITY_SCORE", "bad")])
def test_invalid_inputs(column, value):
    frame = sample()
    frame[column] = value
    with pytest.raises(ValueError):
        rank_snps_within_domain(frame)


def test_empty_schema_and_repeated_ranking():
    empty = rank_snps_within_domain(sample().iloc[:0])
    assert empty.empty
    assert set(sample().columns) <= set(empty.columns)
    result = rank_snps_within_domain(sample())
    assert_frame_equal(result, rank_snps_within_domain(result))
