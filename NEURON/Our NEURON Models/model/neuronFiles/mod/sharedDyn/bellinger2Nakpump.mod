NEURON {
	SUFFIX bellinger2Nakpump
	USEION k READ ko WRITE ik
	USEION na READ nai WRITE ina
	RANGE INaKmax, ink, Kmko, Kmnai
	GLOBAL dummy : prevent vectorization for use with CVODE
}

UNITS {
	(mA) = (milliamp)
	(mV) = (millivolt)
	(mM) = (milli/liter)
}

PARAMETER {
	INaKmax = 2.45e-3 (mA/cm2) <0,1e6>
	Kmnai = 27.9 (mM)    <0,1e6>
	Kmko = 5.3 (mM)    <0,1e6>
}

ASSIGNED {
	celsius (degC)
	v (mV)

	ko (mM)
	nai (mM)

	ik (mA/cm2)
	ina (mA/cm2)

	dummy
}

STATE {
	ink (mA/cm2)	
}

INITIAL {
    ink = 0
}

BREAKPOINT { LOCAL q10 , fnk 
	
	q10 = 3^((celsius - 37)/10 (degC))
	
	if (v < -140) {
		fnk = ((-140) + 150)/((-140) + 200)
	}else{
		fnk = (v + 150)/(v + 200)
	}
				
	ink= q10*INaKmax*fnk/((1 + (Kmnai/nai)^1.5)*(1 + Kmko/ko))
	ina = 3*ink
	ik = -2*ink
}