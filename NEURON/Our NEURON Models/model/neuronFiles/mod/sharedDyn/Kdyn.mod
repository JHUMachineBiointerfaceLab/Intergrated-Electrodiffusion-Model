NEURON {
	SUFFIX Kdyn
	USEION k READ ik WRITE ki, ko
	RANGE base_Dk, base_T, scaled_Dk, d, s, radialP, inclRadial, kbath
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
	base_Dk = 1.85 (um2/ms)
	base_T = 25 (degC)

	: redefine when called
	d = 6.9        (um)
	s = 1.9        (um)
	inclRadial = 1
	kbath = 3      (mM)
	radialP = 1e-4   (um/ms)
}

ASSIGNED { 

    celsius (degC)

	ik (mA/cm2)

	r (um)

	iCrossSectionalArea (um2)
	oCrossSectionalArea (um2)
	membraneCircumference (um)
	barrierCircumference (um)
	
	scaled_Dk (um2/ms)
}

STATE { 
	ki (mM)
	ko (mM)
}

INITIAL {
	r = d/2

	iCrossSectionalArea = PI * r^2
	oCrossSectionalArea = PI * ( (r+s)^2 - r^2 )

	membraneCircumference = 2 * PI * r
	barrierCircumference = 2 * PI * ( r + s )
	
	scaled_Dk = base_Dk * (celsius / base_T)
}

BREAKPOINT { SOLVE conc METHOD sparse }

KINETIC conc {
	: volume per length is cross sectional area
	COMPARTMENT iCrossSectionalArea { ki }
	COMPARTMENT oCrossSectionalArea { ko }

	: longitudinal diffusion
	LONGITUDINAL_DIFFUSION scaled_Dk*iCrossSectionalArea { ki }
	LONGITUDINAL_DIFFUSION scaled_Dk*oCrossSectionalArea { ko }
	
	: membrane current contribution
	~ ki << (-ik/FARADAY * membraneCircumference * (1e4))
	~ ko << (ik/FARADAY * membraneCircumference * (1e4))

    : radial clearance
    ~ ko << (-inclRadial * radialP * barrierCircumference * (ko - kbath))
}