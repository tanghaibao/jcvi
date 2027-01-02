#!/usr/bin/env python3
# -*- coding:utf-8 -*-
#
# test_gff.py
# formats
#
# Created by Haibao Tang on 03/20/21
# Copyright © 2021 Haibao Tang. All rights reserved.
#

import pytest

from jcvi.formats.gff import DefaultOrderedDict, GffLine, format, make_attributes


@pytest.mark.parametrize(
    "attr,gff3,expected",
    [
        (
            "ID=cds00002;Parent=mRNA00002;",
            True,
            DefaultOrderedDict(ID=["cds00002"], Parent=["mRNA00002"]),
        ),
        (
            "ID=g1;Alias=x%2Cy,z;product=alpha%2C mitochondrial;Note=1+1%3D2",
            True,
            DefaultOrderedDict(
                ID=["g1"],
                Alias=["x,y", "z"],
                product=["alpha, mitochondrial"],
                Note=["1+1=2"],
            ),
        ),
        (
            'Gene 22240.t000374; Note "Carbonic anhydrase"',
            False,
            DefaultOrderedDict(Gene=["22240.t000374"], Note=["Carbonic anhydrase"]),
        ),
    ],
)
def test_make_attributes(attr, gff3, expected):
    features = make_attributes(attr, gff3)
    assert features == expected


@pytest.mark.parametrize(
    "gff3_line,parent_key,expected",
    [
        (
            "mRNA00001\t.\tCDS\t1\t100\t.\t+\t.\tID=cds00001;Parent=mRNA00001;",
            "ID",
            "cds00001",
        ),
        (
            "mRNA00001\t.\tCDS\t1\t100\t.\t+\t.\tID=cds00001;Parent=mRNA00001;",
            "Parent",
            "mRNA00001",
        ),
        (
            "Chr1\tMaker\tmRNA\t851\t13757\t.\t+\t.\tID=A014204.m1;geneID=A014204;gene_name=A014204",
            "ID",
            "A014204.m1",
        ),
        (
            "Chr1\tMaker\tmRNA\t851\t13757\t.\t+\t.\tID=A014204.m1;geneID=A014204;gene_name=A014204",
            "geneID",
            "A014204",
        ),
        (
            "Chr1\tMaker\tmRNA\t851\t13757\t.\t+\t.\tID=A014204.m1;geneID=A014204;gene_name=A014204",
            "gene_name",
            "A014204",
        ),
        (
            "Chr1\tMaker\tmRNA\t851\t13757\t.\t+\t.\tID=A014204.m1;geneID=A014204;gene_name=A014204",
            "DOES_NOT_EXIST",
            None,
        ),
    ],
)
def test_parent_key(gff3_line, parent_key, expected):
    gff3_line = GffLine(gff3_line, parent_key=parent_key)
    assert gff3_line.parent == expected


@pytest.mark.parametrize(
    "attrs",
    [
        "ID=g1;Alias=x%2Cy,z;product=alpha%2C mitochondrial;Dbxref=A:1,B:2",
        "ID=g1;Note=first,second%2C third",
    ],
)
def test_update_attributes_escaped_comma(attrs):
    g = GffLine("chr1\tsrc\tgene\t1\t100\t.\t+\t.\t" + attrs)
    g.update_attributes()
    assert g.attributes_text == attrs


def test_format_add_attribute_multiple_values(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text("chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n")
    terms = tmp_path / "Ontology_term.txt"
    terms.write_text("g1\tGO:0008150,GO:0003674\n")
    product = tmp_path / "product.txt"
    product.write_text("g1\talpha, beta\n")
    out = tmp_path / "out.gff"
    format([str(gff), f"--add_attribute={terms},{product}", f"--outfile={out}"])
    row = out.read_text().splitlines()[-1]
    assert row.split("\t")[8] == (
        "ID=g1;Ontology_term=GO:0008150,GO:0003674;product=alpha%2C beta"
    )


def test_format_keeps_multiple_notes(tmp_path):
    gff = tmp_path / "in.gff"
    gff.write_text("chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1;Note=first,second\n")
    out = tmp_path / "out.gff"
    format([str(gff), f"--outfile={out}"])
    row = out.read_text().splitlines()[-1]
    assert row.split("\t")[8] == "ID=g1;Note=first,second"
