cap program drop direct 
program define direct 
syntax varname [fw aw pw iw], GENerate(name) by(varname) [allobs]
tempfile collapsed
local wtvar : subinstr local exp "=" "" 
qui assert `wtvar'>1  
local area "`by'"
tempvar Nd Vd areatag pidj
preserve
qui gen `Nd'=`wtvar'
qui gen `pidj'=(1/`wtvar')
qui gen `Vd'=(`wtvar'-1)*(`varlist'^2)

collapse (mean) `varlist' `Vd' (rawsum) `Nd' [`weight'`exp'], by(`area')
qui replace `Vd'=`Vd'/(`Nd')
qui gen `generate'=`varlist'
qui save `collapsed'
restore 
qui merge n:1 `area' using `collapsed', assert(3) nogen
qui egen `areatag'=tag(`area')
qui gen `generate'_SD=`Vd'^0.5 
qui gen `generate'_CV=100*`generate'_SD/`generate' 
if "`allobs'"=="" {
	foreach var of varlist `generate' `generate'_SD `generate'_CV {
		qui replace `var'=. if `areatag'==0
	}
}


end 
