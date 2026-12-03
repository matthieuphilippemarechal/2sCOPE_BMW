clear all
local file "Results/Resultados_Estimaciones_bootstrap.xlsx"
local apps toothpaste_store111 toothpaste_store89 blp airfare

tempfile all
local first = 1
foreach a of local apps {
    import excel using "`file'", sheet("`a'") firstrow clear
    keep if especificacion == "cambio z2"
    keep if inlist(metodo, "2sCOPE", "BMW") & variable == "cambio"
    * Family B instead: keep if metodo == "Contraste" & inlist(variable, "2sCOPE - IV (cambio)", "BMW - IV (cambio)")
    generate app = "`a'"
    if `first' == 0 append using `all'
    save `all', replace
    local first = 0
}

generate double p = 2 * normal(-abs(t))        // two-sided p-value, normal approximation
sort p
gen threshold = 0.05 / (_N - _n + 1)
generate byte reject_H0 = (p <= threshold)
replace reject_H0 = 0 if _n > 1 & reject_H0[_n-1] == 0

list app metodo t p threshold reject_H0, sep(0) noobs
export excel app metodo t p threshold reject_H0 using "Results/Resultados_Holm.xlsx", firstrow(variables) replace
