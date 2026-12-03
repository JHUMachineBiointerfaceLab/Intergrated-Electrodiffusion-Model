NEURON {
	SUFFIX tigerholmExtrapump
	USEION k WRITE ik
    USEION na WRITE ina
	RANGE pumpik, pumpina, ik, ina

}

UNITS {
	(S) = (siemens)
	(mV) = (millivolts)
	(mA) = (milliamp)
}

PARAMETER {
	pumpik =0	(mA/cm2)
    pumpina =0	(mA/cm2)
}

ASSIGNED {
	ik	(mA/cm2)
    ina (mA/cm2)
}


BREAKPOINT { 
	ik = pumpik 
    ina = pumpina
}
