NEURON {
	SUFFIX bellinger2Leak
	USEION k READ ek WRITE ik
	USEION na READ ena WRITE ina
	RANGE glk, glna
}


UNITS {
	(mA) = (milliamp)
	(mV) = (millivolt)
}

PARAMETER {
	glk = 0.000005186	(mho/cm2)
	glna = 0.00000216	(mho/cm2)

}

ASSIGNED {
	v (mV)

	ek (mV)
	ena (mV)

	ik  (mA/cm2)
	ina (mA/cm2)
}

BREAKPOINT {
	ik = glk * (v - ek)
	ina = glna * (v - ena)
}
