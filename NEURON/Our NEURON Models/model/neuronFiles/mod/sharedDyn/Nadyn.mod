NEURON {
	SUFFIX Nadyn
	USEION na READ ina WRITE nai, nao
	RANGE base_Dna, base_T, scaled_Dna, d, s, radialP, inclRadial, nabath
}

UNITS {
  	(molar) = (1/liter)
  	(mM) = (millimolar)
	(um) = (micron)
	(mA) = (milliamp)
	FARADAY = (faraday) (coulomb)
	PI = (pi) (1)
}

PARAMETER {
	base_Dna = 1.33 (um2/ms)
	base_T = 25 (degC)
	
	: redefine when called
    d = 6.9          (um)
	s = 1.9          (um)
	inclRadial = 1
	nabath = 54      (mM)
	radialP = 1e-4   (um/ms)

}

ASSIGNED { 
    celsius (degC)
    
	ina (mA/cm2)

	r (um)

	iCrossSectionalArea (um2)
	oCrossSectionalArea (um2)
	membraneCircumference (um)
	barrierCircumference (um)
	
	scaled_Dna (um2/ms)
}

STATE { 
	nai (mM)
	nao (mM)
}

INITIAL {
	r = d/2

	iCrossSectionalArea = PI * r^2
	oCrossSectionalArea = PI * ( (r+s)^2 - r^2 )

	membraneCircumference = 2 * PI * r
	barrierCircumference = 2 * PI * ( r + s )
	
	scaled_Dna = base_Dna * (celsius / base_T)
}

BREAKPOINT { SOLVE conc METHOD sparse }

KINETIC conc {
	: volume per length is cross sectional area
	COMPARTMENT iCrossSectionalArea { nai }
	COMPARTMENT oCrossSectionalArea { nao }

	: longitudinal diffusion
	LONGITUDINAL_DIFFUSION scaled_Dna*iCrossSectionalArea { nai }
	LONGITUDINAL_DIFFUSION scaled_Dna*oCrossSectionalArea { nao }
	
	: membrane current contribution
	~ nai << (-ina/FARADAY * membraneCircumference * (1e4))
	~ nao << (ina/FARADAY * membraneCircumference * (1e4))
	
	: radial clearance
	~ nao << (-inclRadial * radialP * barrierCircumference * (nao - nabath))

}