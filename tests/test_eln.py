# Copyright The NOMAD Authors.
#
# This file is part of NOMAD. See https://nomad-lab.eu for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
"""Tests for how the XPS reader uses the values of the ELN file."""

import pytest

from pynxtools_xps.reader import XPSReader

SAMPLE = "/ENTRY/SAMPLE[sample]"


def test_eln_file_keys_get_the_xps_names(tmp_path):
    """
    pynxtools reads the ELN file, and the XPS reader only names how keys are
    renamed. For example, "sample" becomes "SAMPLE[sample]" and a date
    becomes text.
    """
    eln_file = tmp_path / "eln.yaml"
    eln_file.write_text(
        "sample:\n  name: Au foil\nstart_time: 2024-05-01T10:00:00+00:00\n"
    )
    reader = XPSReader()
    reader.handle_eln_file(str(eln_file))

    assert reader.eln_data[f"{SAMPLE}/name"] == "Au foil"
    assert reader.eln_data["/ENTRY/start_time"] == "2024-05-01T10:00:00+00:00"


@pytest.mark.parametrize(
    "eln_data, expected",
    [
        # One formula gives its elements in Hill order: C first, then H,
        # then the others in alphabetical order.
        pytest.param(
            {f"{SAMPLE}/SUBSTANCE[substance]/molecular_formula_hill": "C2H6O"},
            {f"{SAMPLE}/atom_types": "C, H, O"},
            id="one-formula",
        ),
        # Two formulas in one sample give all elements once, in alphabetical order.
        pytest.param(
            {
                f"{SAMPLE}/SUBSTANCE[oxide]/chemical_formula": "Fe2O3",
                f"{SAMPLE}/SUBSTANCE[metal]/chemical_formula": "Au",
            },
            {f"{SAMPLE}/atom_types": "Au, Fe, O"},
            id="two-formulas",
        ),
        # A formula for one entry gives the atom types of that entry only.
        pytest.param(
            {"/ENTRY[scan_1]/SAMPLE[sample]/SUBSTANCE[s]/chemical_formula": "SnO2"},
            {"/ENTRY[scan_1]/SAMPLE[sample]/atom_types": "O, Sn"},
            id="formula-for-one-entry",
        ),
        # Atom types that the ELN gives itself are kept as they are.
        pytest.param(
            {
                f"{SAMPLE}/SUBSTANCE[substance]/chemical_formula": "SnO2",
                f"{SAMPLE}/atom_types": "Sn",
            },
            {f"{SAMPLE}/atom_types": "Sn"},
            id="atom-types-given",
        ),
    ],
)
def test_atom_types_from_formulas(eln_data, expected):
    """The elements of each chemical formula in the ELN become atom types."""
    reader = XPSReader()
    reader.eln_data = dict(eln_data)
    reader._add_atom_types()

    for key, value in expected.items():
        assert reader.eln_data[key] == value


@pytest.mark.parametrize(
    "key, expected",
    [
        # The value for this entry comes first.
        pytest.param("/ENTRY[scan_1]/SAMPLE[sample]/name", "only scan_1", id="entry"),
        # Without one, the value for all entries is used.
        pytest.param("/ENTRY[scan_2]/SAMPLE[sample]/name", "all scans", id="all"),
        # The ELN key "/ENTRY/instrument/name" is not the same key, but it has
        # the same instance names ("instrument", "name"), so it is found too.
        pytest.param(
            "/ENTRY[scan_1]/INSTRUMENT[instrument]/name", "XPS lab", id="names"
        ),
    ],
)
def test_eln_lookup(key, expected):
    """
    The XPS reader uses the ELN lookup of pynxtools: first the exact key,
    then the key for all entries, then a key with the same instance names.
    """
    reader = XPSReader()
    reader.eln_data = {
        "/ENTRY[scan_1]/SAMPLE[sample]/name": "only scan_1",
        f"{SAMPLE}/name": "all scans",
        "/ENTRY/instrument/name": "XPS lab",
    }

    assert reader.get_eln_data(key, "") == expected
