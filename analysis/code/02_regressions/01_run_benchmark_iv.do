version 15.0
clear all
set more off

capture confirm file "regression_IV_shifts_revised_with_poburb.do"
if _rc {
    di as error "Run this wrapper from the PM2.5 repo root."
    exit 601
}

do "regression_IV_shifts_revised_with_poburb.do"
