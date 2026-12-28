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
"""Tests for what the XPS reader shows first and for the last clean-up."""

import pytest
from pynxtools.dataconverter.template import Template

from pynxtools_xps.parsers.base import ParsedSpectrum
from pynxtools_xps.reader import XPSReader


def make_reader(entry_names: list[str]) -> XPSReader:
    """A reader that has read one empty spectrum for each entry name."""
    reader = XPSReader()
    reader.parsed = {name: ParsedSpectrum() for name in entry_names}
    return reader


@pytest.mark.parametrize(
    "entry_names, expected",
    [
        # The first survey spectrum is shown first.
        pytest.param(
            ["Au__Au4f", "Au__Survey", "O2__Survey"], "Au__Survey", id="survey"
        ),
        # Without a survey, the first entry is shown first.
        pytest.param(["Ag__Ag3d", "Ag__VB"], "Ag__Ag3d", id="no-survey"),
        # Without entries, there is nothing to show.
        pytest.param([], None, id="no-entries"),
    ],
)
def test_default_entry(entry_names, expected):
    """The file opens with the first survey spectrum, if there is one."""
    assert XPSReader().default_entry(entry_names) == expected


def test_fits_are_shown_first():
    """
    An entry with a fit shows its fit, and the other entries show their data.
    The file opens with the first fit.
    """
    reader = make_reader(["FeO__Fe2p", "FeO__Survey"])
    template = Template()
    template["/ENTRY[FeO__Fe2p]/FIT[fit]/title"] = "Fe 2p fit"
    template["/ENTRY[FeO__Fe2p]/title"] = "Fe 2p"
    template["/ENTRY[FeO__Survey]/title"] = "Survey"

    reader.finalize(template)

    assert template["/ENTRY[FeO__Fe2p]/@default"] == "fit"
    assert template["/ENTRY[FeO__Survey]/@default"] == "data"
    assert template["/@default"] == "FeO__Fe2p/fit"


def test_fit_keys_without_values_do_not_count():
    """
    The config file gives keys for a fit in every entry. Only a fit with
    values counts, so here the survey is shown first.
    """
    reader = make_reader(["FeO__Fe2p", "FeO__Survey"])
    template = Template()
    template["/ENTRY[FeO__Fe2p]/FIT[fit]/title"] = None
    template["/ENTRY[FeO__Fe2p]/title"] = "Fe 2p"
    template["/ENTRY[FeO__Survey]/title"] = "Survey"

    reader.finalize(template)

    assert template.get("/ENTRY[FeO__Fe2p]/@default") is None
    assert template["/@default"] == "FeO__Survey"


def test_units_without_values_are_left_out():
    """
    The config files give fixed units, e.g. "s" for the duration. If a file
    has no duration, the unit alone is left out instead of being written.
    """
    reader = make_reader(["Au__Survey"])
    template = Template()
    template["/ENTRY[Au__Survey]/title"] = "Survey"
    template["/ENTRY[Au__Survey]/duration/@units"] = "s"
    template["/ENTRY[Au__Survey]/energy"] = 100.0
    template["/ENTRY[Au__Survey]/energy/@units"] = "eV"

    reader.finalize(template)

    assert "/ENTRY[Au__Survey]/duration/@units" not in template
    assert template["/ENTRY[Au__Survey]/energy/@units"] == "eV"
