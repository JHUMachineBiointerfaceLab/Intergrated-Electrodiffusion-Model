NEURON {
	SUFFIX bellinger2Axnode
	USEION k READ ek WRITE ik
	USEION na READ ena WRITE ina
	RANGE gnapbar, gnabar, gkbar, glna, glk
	RANGE mp_inf, m_inf, h_inf, s_inf
	RANGE tau_mp, tau_m, tau_h, tau_s

	RANGE ina_f, ina_p, ina_l
	RANGE ik_s, ik_l
}


UNITS {
	(mA) = (milliamp)
	(mV) = (millivolt)
}

PARAMETER {
	gnapbar = 0.05	(mho/cm2)
	gnabar	= 3.0	(mho/cm2)
	gkbar   = 0.07 	(mho/cm2)
	glna	= 0.0000987 (mho/cm2)
	glk	= 0.0048428 (mho/cm2)

}

STATE {
	mp m h s
}

ASSIGNED {
	v (mV)

	ek (mV)
	ena (mV)

	ina     (mA/cm2)
	ina_f   (mA/cm2)
	ina_p	(mA/cm2)
	ina_l   (mA/cm2)

	ik      (mA/cm2)
	ik_s	(mA/cm2)
	ik_l    (mA/cm2)

	mp_inf
	m_inf
	h_inf
	s_inf

	tau_mp (ms)
	tau_m (ms)
	tau_h (ms)
	tau_s (ms)
	
	celsius (degC)
	
	q10_1
	q10_2
	q10_3
}

BREAKPOINT {
	SOLVE states METHOD cnexp
	ina_f = gnabar * m*m*m*h * (v - ena)
	ina_p = gnapbar * mp*mp*mp * (v - ena)
	ina_l   = glna * (v - ena)

	ina = ina_f + ina_p + ina_l

	ik_s   = gkbar * s * (v - ek)
	ik_l   = glk * (v - ek)

	ik = ik_s + ik_l
}

DERIVATIVE states {   : exact Hodgkin-Huxley equations
    evaluate_fct(v)
	mp'= (mp_inf - mp) / tau_mp
	m' = (m_inf - m) / tau_m
	h' = (h_inf - h) / tau_h
	s' = (s_inf - s) / tau_s
}

UNITSOFF

INITIAL {
	q10_1 = 2.2 ^ ((celsius-20)/ 10 )
	q10_2 = 2.9 ^ ((celsius-20)/ 10 )
	q10_3 = 3.0 ^ ((celsius-36)/ 10 )

	evaluate_fct(v)
	mp = mp_inf
	m = m_inf
	h = h_inf
	s = s_inf
}

PROCEDURE evaluate_fct(v(mV)) { LOCAL a,b

	a = vtrap1(v)
	b = vtrap2(v)
	tau_mp = 1 / ((a + b)*q10_1)
	mp_inf = a / (a + b)

	a = vtrap6(v)
	b = vtrap7(v)
	tau_m = 1 / ((a + b)*q10_1)
	m_inf = a / (a + b)

	a = vtrap8(v)
	b = 12.6 / (1 + Exp(-(v+21.8)/13.4))
	tau_h = 1 / ((a + b)*q10_2)
	h_inf = a / (a + b)

	if (v < -80) {
		a = 0.3 / (Exp(((-80)+43)/-5) + 1) 
		b = 0.03 / (Exp(((-80)+80)/-1) + 1)
	}else{
		a = 0.3 / (Exp((v+43)/-5) + 1) 
		b = 0.03 / (Exp((v+80)/-1) + 1)
	}
	tau_s = 1 / ((a + b)*q10_3)
	s_inf = a / (a + b)
}

FUNCTION vtrap1(x) {
	if (fabs((x+17)/10.2) < 1e-6) {
		vtrap1 = 0.0353*10.2
	}else{
		vtrap1 = (0.0353*(x+17)) / (1 - Exp(-(x+17)/10.2))
	}
}

FUNCTION vtrap2(x) {
	if (fabs((x+24)/10) < 1e-6) {
		vtrap2 = 0.000883*10
	}else{
		vtrap2 = (0.000883*(-(x+24))) / (1 - Exp((x+24)/10))
	}
}

FUNCTION vtrap6(x) {
	if (fabs((x+11.4)/10.3) < 1e-6) {
		vtrap6 = 6.57*10.3
	}else{
		vtrap6 = (6.57*(x+11.4)) / (1 - Exp(-(x+11.4)/10.3))
	}
}

FUNCTION vtrap7(x) {
	if (fabs((x+15.7)/9.16) < 1e-6) {
		vtrap7 = 0.304*9.16
	}else{
		vtrap7 = (0.304*(-(x+15.7))) / (1 - Exp((x+15.7)/9.16))
	}
}

FUNCTION vtrap8(x) {
	if (fabs((x+104)/11) < 1e-6) {
		vtrap8 = 0.34*11
	}else{
		vtrap8 = (0.34*(-(x+104))) / (1 - Exp((x+104)/11)) 
	}
}

FUNCTION Exp(x) {
	if (x < -100) {
		Exp = 0
	}else{
		Exp = exp(x)
	}
}

UNITSON
