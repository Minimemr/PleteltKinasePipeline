import sys
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[1]
        / "PythonScriptKinase"
    ),
)

from step_3_platelet_kinase_pipeline_string_relationship_retriever_with_variable_flavor import (
    retrieve_string_network,
)


class RetrieveStringNetworkTests(unittest.TestCase):
    def retrieve(self, flavour, score_column):
        response = Mock()
        response.raise_for_status.return_value = None
        response.text = (
            "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\t"
            f"{score_column}\n"
            f"id_a\tid_b\tPROTEIN_A\tPROTEIN_B\t0.8\n"
            f"id_b\tid_a\tPROTEIN_B\tPROTEIN_A\t0.8\n"
        )
        with patch(
            "step_3_platelet_kinase_pipeline_string_relationship_retriever_with_variable_flavor.requests.post",
            return_value=response,
        ):
            return retrieve_string_network(
                ["id_a", "id_b"], flavour=flavour
            )

    def test_typed_network_removes_reverse_interaction(self):
        network = self.retrieve("typed", "functional_combined_score")

        self.assertEqual(len(network), 1)
        self.assertEqual(network.loc[0, "stringId_A"], "id_a")
        self.assertEqual(network.loc[0, "stringId_B"], "id_b")

    def test_confidence_network_is_not_deduplicated(self):
        network = self.retrieve("confidence", "score")

        self.assertEqual(len(network), 2)


if __name__ == "__main__":
    unittest.main()
