#!/usr/bin/env python3
"""Fast synthetic checks for CR selection; no McCleary data or MAFFT required."""
from control_region_block_selection import (
    choose_region, circular_interval, normalize_region, interval_bp)


def region(note, interval, tier="tier1", acc="NC_TEST"):
    return dict(source="misc_feature", note=note, intervals=[interval],
                acc=acc, vocabulary_tier=tier)


def main():
    L=1000
    gap=dict(candidate_defined="1",gap_start_1based="900",
             gap_end_1based="150")
    dloop=[region("D-loop",(400,550))]
    cr=[region("AT-rich region",(200,350),"tier2")]
    # OriH in longest, even when other candidates exist.
    choice,audit=choose_region(gap,dloop,cr,{950,990,1,2},L)
    assert choice[0]=="longest_gene_free" and choice[4]=="orih_full",choice

    # OriH absent from longest but in D-loop: correct fallback.
    choice,_=choose_region(gap,dloop,cr,{420,430},L)
    assert choice[0]=="genbank_dloop" and choice[4]=="orih_full",choice

    # OriH absent from longest and D-loop, but in expanded CR.
    choice,_=choose_region(gap,dloop,cr,{220,230},L)
    assert choice[0]=="genbank_cr" and choice[4]=="orih_full",choice

    # Predicted OriH but no matching candidate: default provisional fallback.
    choice,_=choose_region(gap,dloop,cr,{700,710},L)
    assert choice[0]=="longest_gene_free" and choice[4]=="orih_not_contained",choice
    choice,_=choose_region(gap,dloop,cr,{700,710},L,allow_unmatched=False)
    assert choice is None,choice

    # No OriH prediction: use longest without claiming it is validated.
    choice,_=choose_region(gap,dloop,cr,None,L)
    assert choice[0]=="longest_gene_free" and choice[4]=="no_orih_prediction",choice

    # Oversized longest must fall back rather than cause downstream omission.
    choice,_=choose_region(gap,dloop,cr,{420,430},L,max_region_bp=200)
    assert choice[0]=="genbank_dloop",choice

    # GenBank CR1 and CR2 are not concatenated.
    choice,_=choose_region(None,[],[
        region("CR1",(100,110)),region("CR2",(111,120))
    ],{105,115},L,allow_unmatched=False)
    assert choice is None,choice

    # Circular split D-loop is reconstructed to a single wrapping interval.
    split=region("D-loop",(900,1000))
    split["intervals"]=[(900,1000),(1,50)]
    assert normalize_region(split,L)==(900,50)
    assert interval_bp((900,50),L)==151
    assert circular_interval(900,0,L)==(900,L)
    print("PASS control region candidate priorities and circular geometry")


if __name__=="__main__":
    main()
