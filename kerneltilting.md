# Correcting kernel tilting and hardening in convolution/superposition dose calculations for clinical divergent and polychromatic photon beams

H. Helen Liu

Division of Radiation Oncology, Mayo Clinic and Foundation, Rochester, Minnesota 55905

T. Rock Mackie

Department of Medical Physics, University of Wisconsin, Madison, Wisconsin 53706

Edwin C. McCullough

Division of Radiation Oncology, Mayo Clinic and Foundation, Rochester, Minnesota 55905

Received 13 September 1996; accepted for publication 2 September 1997

To account for clinical divergent and polychromatic photon beams, we have developed kernel tilting and kernel hardening correction methods for convolution dose calculation algorithms. The new correction methods were validated by Monte Carlo simulation. The accuracy and computation time of the our kernel tilting and kernel hardening correction methods were also compared to the existing approaches including terma divergence correction, dose divergence correction methods, and the effective mean kernel method with no kernel hardening correction. Treatment ﬁelds of 10 10–40 40 cm2 ﬁeld size at source to axis distance SAD with source to source distances

SSDs of 60, 80, and 100 cm, and photon energies of 6, 10, and 18 MV have been studied. Our results showed that based on the relative dose errors at a depth of 15 cm along the central axis, the terma divergence correction may be used for ﬁelds smaller than 10 10 cm2 with a SSD larger than 80 cm; the dose divergence correction with an additional kernel hardening correction can reduce dose error and may be more applicable than the terma divergence correction. For both these methods, the dose error increased linearly with the depth in the phantom; the 90% isodose lines at the depth of 15 cm were shifted by about 2%–5% of the ﬁeld width due to signiﬁcant underestimation of the penumbra dose. The kernel hardening effect was less prominent than the kernel tilting effect for clinical photon beams. The dose error by using nonhardening corrected kernel is less than 2.0% at a depth of 15 cm along the central axis, yet it increased with a smaller ﬁeld size and lower photon energy. The kernel hardening correction could be more important to compute dose in the ﬁelds with beam modiﬁers such as wedges when beam hardening is more signiﬁcant. The kernel tilting correction and kernel hardening correction increased computation time by about 3 times, and 0.5–1 times, respectively. This can be justiﬁed by more accurate dose calculations for the majority of clinical treatments. © 1997 American Association of Physicists in Medicine.

S0094-2405 97 01511-3

Key words: convolution/superposition, beam divergence, beam hardening, kernel tilting correction, kernel hardening correction

#### I. INTRODUCTION

Photon dose computation with convolution models assumes kernel invariance, which requires the photon dose kernel to be constant with spatial locations in the calculation phantom. When this condition is satisﬁed, convolution can be performed more efﬁciently using a fast Fourier transform.1,2 However, in clinical treatments, patient inhomogeneities, as well as beam divergence and polychromaticity, cause kernel variation in various ways. Thus, alternative approaches based on superposition algorithms with additional correction methods have been developed3–12 to account for the lack of kernel invariance in patients.

In the earlier development of the convolution algorithms, Mackie et al.5,13 found that kernel tilting caused about a 1% dose difference along the central axis for a divergent 20

20 cm2 ﬁeld at a 100 cm SSD. Ahnesjo¨7 noted that kernel tilting also depended on the ﬁeld SSD, and could result in

more than a 2% dose error along the central axis in a cobalt-60 beam with 16 cm in diameter. Sharpe et al.12 studied the effect of kernel tilting more comprehensively for square ﬁelds with different ﬁeld sizes, SSDs, and monoenergetic photon beams. They found that dose error, particularly at the beam penumbra, could be more than 3.0% for the large ﬁeld size, shorter SSD, and higher beam energy. A dose inverse square correction9 has also been used to address the kernel tilting problem, yet its accuracy and applicability have not been fully investigated. Although kernel tilting corrections for the convolution algorithms using Cartesian dose kernels have been shown,5,7,12 this correction is not available yet from the literature for a collapsed cone based convolution algorithm.6,8 Thus, in this work, a beam divergence correction algorithm was developed, whose accuracy and calculation efﬁciency were compared to the other available methods, including the dose inverse square correction.

With respect to beam polychromaticity, most studies have

- 1729 Med. Phys. 24 „11…, November 1997 0094-2405/97/24„11…/1729/13/$10.00 © 1997 Am. Assoc. Phys. Med. 1729

##### 1730 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1730

found that beam hardening does not cause signiﬁcant dose error along the central axis.5,7–10,14,15 Mackie and Ahnesjo¨ et al.5,7–9 used the mean mass attenuation coefﬁcient corrected for beam hardening in calculating terma. Mackie et al. has mentioned that correction factors5 could be used to address the ﬁnal dose error due to kernel invariance. This approach has been used in a kernel hardening correction,9 in which the dose error along the central axis was ﬁt to a linear model to be applied for a dose calculation. Metcalfe et al.14 have computed photon energy ﬂuence directly based on an integration of those from each photon energy bin, instead of correcting for change of mean mass attenuation coefﬁcient. They have noted that dose error due to kernel hardening was insigniﬁcant, provided that terma was computed accurately. Hoban et al.10,15 have also used a kernel hardening correction based on the kerma-to-terma ratio applied to the separate calculations of the primary and scattered dose components. Because these available kernel hardening corrections only use depth-dependent correction factors, in this work, we have developed a new kernel hardening correction algorithm to account generically for the spectrum shift in the phantom, including those due to off-axis softening, beam hardening by a physical wedge, as well as beam hardening by a patient phantom.

The motivations of this work are the following: ﬁrst, from the available literature, the kernel tilting and hardening corrections have rarely been combined together to address clinical divergent and polyenergetic photon beams, thus the effect of beam divergence and hardening using an invariant dose kernel is still not clear for photon beams generated by linear accelerators; second, because the calculation time will be increased using the kernel invariance corrections, the balance between the calculation accuracy and efﬁciency needs to be addressed. This work provides a thorough study for a wide variety of clinical treatment situations, with respect to how accuracy is compromised to speed up the dose calculation, or vice versa. Thus, besides theoretical developments of the correction algorithms, in this paper we offer more practical information for clinical applications of the convolution method.

The paper has been organized as follows. We ﬁrst examine the effect of beam divergence and our proposed kernel tilting correction method for monoenergetic isotropic photon sources. Second, the beam hardening effect and our kernel hardening correction are studied using polyenergetic parallel photon sources to separate beam divergence and beam polychromaticity. In the end, the kernel tilting and hardening corrections are combined for clinical divergent and polychromatic beams. In each case, the accuracy and computation time of the new correction methods were compared to Monte Carlo simulation results as well as to those of the existing approaches. Monte Carlo simulation was used in place of direct measurements, because individual factors affecting dose distributions need to be isolated, which is difﬁcult to achieve through measurements.

![image 3](1997_images/imageFile3.png)

FIG. 1. Illustration of the convolution dose calculation process. Terma T(r) is convolved with photon dose kernel K(r) represented by the ellipses to give a dose distribution D(r) in the phantom.

#### II. MATERIALS AND METHODS

A convolution dose calculation method6,8,16 states that photon dose D(E,r) can be calculated as a convolution between terma total energy released to medium T(E,r) and the photon dose kernel K(E,r) Fig. 1 , expressed as

D E,r T E,r K E,r r d3r , 1

in which the terma T(E,r) is computed from the product of photon energy E(J), ﬂuence (cm 2), and mass attenuation coefﬁcient / (cm2/kg),

T E,r

E

E,r E. 2

Thus, terma has the same unit as dose J/kg or Gy . The photon dose kernel K(E,r) describes the distribution of relative energy deposition at point r per unit volume following the initial photon interaction at the origin of the kernel,

dE r Ed3r

K E,r

. 3 This dose kernel has a unit of cm 3.

In a collapsed cone based convolution algorithm,6,8 dose kernels in water have been calculated by Monte Carlo simulation17 in a kernel sphere, which is usually separated into 24 concentric radial shells and 48 cones, i.e., 1152 kernel elements.17 The kernel value is the relative energy deposited in each kernel element per unit volume, speciﬁed by its radius and polar angle because of the axial symmetry of the kernel. In calculating the dose in a phantom with rectilinear voxels, ray tracing is used to transform the kernel spherical coordinates to Cartesian coordinates. Thus, sampling rays are casted three dimensionally from a dose deposition point (x,y,z) the center of a rectilinear voxel , with certain azimuth and zenith angular resolution. A sampling ray transverse a particular voxel (x ,y ,z ), is determined for the dose kernel value K (x ,y ,z ) (x,y,z) and the resulting

##### 1731 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1731

fraction of dose deposition in (x,y,z) due to terma deposition in (x ,y ,z ), i.e., T(x ,y ,z )K (x ,y ,z )

(x,y,z) . The total dose value D(x,y,z) is an integration of dose fractions represented by all the sampling rays. The above process has been referred to as convolution from the dose deposition point of view.13 Conversely, if the dose needs to be computed in a full three-dimensional 3D volume, convolution from the terma deposition point of view is more often used, in which the spherical ray tracing is started from each primary photon interaction point, rather than from the dose deposition site. In this case, each sampling ray will distribute the appropriate kernel energy from the terma deposition in voxel (x ,y ,z ).

Compared to the convolution method using Cartesian dose kernels, the collapsed cone based convolution method can be more efﬁcient, yet without sacriﬁcing the dose accuracy. This is because only those voxels intersected by the sampling rays need to be sampled, rather than every voxel in the volume. Thus, this convolution algorithm is more favorable in clinical practice. In fact, it has formed the base of the dose calculation algorithm in the commercial treatment planning systems, such as the Pinnacle 3D system ADAC Laboratories, Milpitas, CA .

A. Correction for beam divergence

An ideal photon source for convolution to be applied is a parallel nondivergent photon beam, for which the dose kernel remains the same orientation within the irradiated volume. For a divergent photon source, the kernel is directed toward the photon source, i.e., each kernel has a unique tilting angle associated with the direction of the incident photon. Theoretically, tilted kernels should be used in the convolution method. This can be a time consuming process because each sampled dose kernel value K (x ,y ,z )

(x,y,z) need to be adjusted to a different tilting angle. The kernel tilting correction methods have been proposed for other convolution algorithms such as the one based on the ﬁnite-size photon pencil beam,11 and based on the Cartesian dose kernel.12 For the collapsed cone based convolution method, two simple approaches are used conventionally, which are discussed brieﬂy below. They either correct for terma divergence or dose divergence within the phantom,5,7,9 but both use a nontilted kernel.

![image 4](1997_images/imageFile4.png)

FIG. 2. Illustration of the kernel tilting process. A photon comes from (x0 ,y0 ,z0), interacts at (x ,y ,z ), and distributes dose to (x,y,z). S1 is a kernel sampling ray in the vertical kernel system K1, with kernel polar angle

. K2 is the tilted kernel system, which is represented by the vector TK( T , T). S1 becomes a different sampling ray in K2, with a new kernel polar angle t .

allel to the central axis of the photon beam throughout the phantom. This method is abbreviated as the ‘‘TD’’ correction thereafter.

### 2. Dose divergence correction

The nontilted kernel used in the above method may result in a more than 3.0% dose inaccuracy for certain ﬁelds, as have been shown by Ahnesjo¨.7 Thus, an alternative approach has been used9 to approximately account for the lack of kernel tilting in the previous approach. In this method, the ﬁnal dose distribution rather than the terma distribution is treated as being divergent from a point source. Thus, instead of carrying the divergence correction factor (r0 /r )2 for T(E,r ) inside the convolution, a divergence correction factor (r0 /r)2 is applied to the dose, expressed as

2

r0 r

TND E,r K E,r r d3r , 5

D E,r

in which TND(E,r ) stands for nondivergent terma distribution computed as in Eq. 4 , but with the omission of the

(r0 /r )2 term. Again an invariant nontilted kernel is used in the computation. This method is abbreviated as the ‘‘DD’’ correction thereafter.

### 1. Terma divergence correction

Assuming the photon beam has a ﬂuence of (E,r0) incident on the phantom surface, terma at r in the phantom

Fig. 1 can be expressed as

T E,r

r0 r

2

exp„ E r r0 …

E

E,r0 E. 4

The ﬁrst two factors account for the ﬂuence decrease as results of beam divergence and attenuation, respectively, within the phantom. This approach does not account for kernel variation but rather uses a uniformly oriented kernel par-

### 3. Kernel tilting correction

We have developed a kernel tilting correction algorithm to be combined with the terma divergence approach. Figure 2 shows the diagram of the kernel tilting process. In this ﬁgure, (x,y,z) is the position where the dose is to be computed; (x ,y ,z ) is the position where the photon interacts, or the origin of the dose kernel; (x0,y0,z0) is the photon source position. S1 is a kernel sampling ray with polar angle

in the vertical kernel system K1, which is parallel to the central axis of the beam z axis . K2 is the tilted kernel, speciﬁed by a vector TK with azimuth angle T and zenith angle T . S1 becomes another vector S1 in the K2 system, with a new polar angle t . This is to say that the kernel

- 1732 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1732

value represented by S1 in K1 is different from that of S1 in K2. To ﬁnd the new vector S1 in the K2 system, the following geometrical transformation can be used:

- i
- j
- k

c1c2 s1c2 s2

s1 c1 0.0 c1s2 s1s2 c2

- i
- j
- k

, 6

in which, (i,j,k) and (i ,j ,k ) represent the rectilinear position indexes of S1 in K1 and S1 in K2, respectively; and

- s1 sin T , c1 cos T ;
- s2 sin T , c2 cos T . 7

Thus, the transformed sampling ray of S1 is used instead, to sample the tilted kernel K2. In Fig. 2, since K2 is rotated away from (x,y,z), S1 in K2 contributes less fractional kernel energy than S1 in K1, due to the fact that kernel energy is more forward distributed along the incident photon direction.

In reality, because the dose kernel is rotational symmetry about the incident photon direction, the kernel is speciﬁed only by radius r and polar angle . Therefore, the transformation from S1 to S1 does not change the radius r, but rather only changes the polar angle from in K1 to t in K2. The new t is the angle between S1 and the z axis of the K2 system or TK vector; see Fig. 2 , and can be calculated from the dot product of the two vectors, i.e.,

#### S1 –TK S1 – TK

t Arccos

. 8

Thus, the new angle t is used to sample the kernel value during the convolution based on the dose deposition point of view.

To compute the dose from the terma deposition point of view, the 3D geometrical transformation of the sampling ray described by Eq. 6 would be required. This is because rotation of the kernel redistributes the sampling rays from the kernel origin. Thus, the new positions of a ray in the Cartesian dose grid need to be recomputed based on Eq. 6 , a method similar to what Sharpe et al.12 has proposed previously. Kernel tilting based on the dose deposition point of view could be more efﬁcient, because only the polar angle based on the vector dot product needs to be calculated, while from the terma point of view, the time-consuming 3D transformation would be required for each sampling ray.

To avoid discretization errors, spline interpolation is used to sample the kernel at the exact angle t from the kernel matrix. Thus three discrete angles neighboring t are used in the kernel sampling and spline interpolation. Another important factor that has to be taken into account is to preserve the total energy for the tilted kernel, i.e., the total energy from the tilted kernel should equal to that of the untilted kernel. This is achieved by using the solid angle deﬁned by the kernel polar angle differentiated kernel in the kernel sampling process, i.e.,

K2 r, t

dK1 r, d

d t , 9

in which d 2 sin d , d t 2 sin t d t . 10

This kernel normalization method is critical for the kernel tilting correction, otherwise the dose calculation will incur spurious errors due to the violation of energy conservation in the volume. The above expression only needs to be applied for the dose calculations from the dose deposition point of view. From the terma deposition point of view, the kernel energy carried by the sampling rays from tilted kernel will be distributed to different voxels.

This kernel tilting method will be abbreviated as the ‘‘KT’’ correction. It was validated by the EGS4 Monte Carlo simulation code DOSXYZ,18 which computes dose in rectilinear voxels. The calculated dose distributions based on the terma divergence, dose divergence, and our kernel tilting correction methods were compared to Monte Carlo simulation results. Open ﬁelds with a SSDs of 50 and 80 cm, ﬁeld sizes of 10 10 cm2 and 20 20 cm2 including asymmetric ﬁelds, were studied. To isolate the beam divergence effect alone, the calculations were done for monoenergetic 2–6 MeV divergent photon beams, which approximate the effective mean energies of the polyenergetic clinical photon beams of 6–18 MV.

B. Correction for beam hardening

For a polyenergetic photon beam, ideally, the convolution dose calculation should be computed for each spectral bin3 using available monoenergetic photon dose kernels Eq. 1 , i.e.,

D r dD E,r /dE dE

E E / d E,r /dE K E,r r dE d3r , 11

in which d (E,r )/dE is the photon spectrum in cm 2 MeV 1. This method is referred to as the component method ‘‘COMP.’’ The computation time of this method will be directly proportional to the number of energy bins of the spectrum, as the convolution has to be done multiple times.

A more efﬁcient method is the ‘‘effective mean kernel’’

method,7–9 which uses a mean photon dose kernel Km(r) for the polychromatic source computed from the beam spectrum, i.e.,

D r Tm r Km r r d3r , 12 where

Tm r E E / d E,r /dE dE, 13

Km r

E E / d E,r /dE K E,r dE E E / d E,r /dE dE

, 14

- 1733 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1733

in which Km(r) is the effective mean kernel based on terma weighting from each spectral bin. Both the mean terma

Tm(r) and the mean kernel Km(r) are depth dependent, because the spectrum d (E,r)/dE is a function of beam pen-

etration. Since Km(r) cannot be easily computed for each depth during the convolution process, the spectrum at the

phantom surface is usually used to compute Km(r) as an approximation. The effective mean kernel method using the surface spectrum to calculate the kernel is abbreviated as the ‘‘NKH’’ non-kernel hardening method. This method obviously introduces calculation inaccuracy without accounting for the kernel hardening effect. Other correction methods attempting to address the kernel hardening are based on using a depth-dependent dose correction factor, either derived from the central axis depth dose ratio8,9 or the kerma-toterma ratio.10,15

It has been shown previously9 that the dose at a particular depth can be computed accurately by using the precomputed hardened kernel at that depth. Thus, we have obtained a kernel hardening correction algorithm based on the fact that the hardening of the kernel has slow variation with respect to beam penetration. Therefore, the effective mean kernel Km(r) at any depth d in the phantom can be computed accurately by interpolation of the mean kernels at a few selected depths, i.e.,

Km d f„Km d0 ,Km d1 ,Km d2 … 15

where f stands for an interpolation operator three-point linear interpolation is sufﬁcient , and d0, d1, d2 stand for three different depths, which can be taken at the surface, center, and bottom of the phantom. The energy spectra at d0, d1, d2 were used to precompute Km(d0), Km(d1), and Km(d2), thus Km(d) was interpolated in real time during convolution. The terma was calculated by using Eq. 14 as a direct integration of the terma from each energy bin. The effective mean kernel method using the interpolated kernels as the kernel hardening correction is abbreviated as the ‘‘KH’’ method.

Apart from beam hardening in the phantom, additional photon spectrum variations can be caused by other factors, including off-axis softening for photon beams from linear accelerators, attenuation by physical wedges or other beam modiﬁers, etc. The kernel variation due to these factors can be accounted for using the same kernel hardening correction, provided that the amount of spectrum shifting is known. For example, we have incorporated the kernel hardening correction in calculating the dose for photon beams with physical wedges. The kernel at any location in the phantom (x ,y ,z ) was computed again by using Eq. 15 , except in this case, the depth d of Km is contributed by the distances that the photon beam penetrating through the wedge as well as through the phantom. The distance through the wedge was further converted to the equivalent distance in water by accounting for different photon attenuation in the wedge and in water. The same approach has been used for correcting offaxis softening for clinical photon beams, provided that the spectrum change as a function of distance away from the central axis can be estimated.

To verify our kernel hardening correction method, parallel

to avoid the inﬂuence of the beam divergence effect photon beams of polyenergetic 6, 10, and 18 MV were used. The spectra of the 6 and 10 MV photon beams were from a Monte Carlo study of linear accelerators.19 The 18 MV spectrum was based on the 15 MV spectrum,19 but was adjusted by least square ﬁtting of the calculated central axis depth dose to our clinical measurement data. Results from Monte Carlo simulation DOSXYZ program and convolution calculations using the component method, the effective mean kernel method with and without our kernel hardening correction, were compared.

C. Combination of beam divergence and beam hardening corrections

For divergent and polyenergetic clinical photon beams, our kernel tilting and kernel hardening corrections were combined in the convolution algorithm. Thus, the kernel at any arbitrary depth within the phantom is ﬁrst interpolated from the precomputed kernels at a few different depths, and then corrected for the kernel tilting. Dose computed with our composite kernel tilting and hardening corrections were veriﬁed by Monte Carlo simulation DOSXYZ program . Isotropic point photon sources with polyenergetic 6, 10, and 18 MV spectra were used for the dose calculations. Monte Carlo simulation has been used to validate the convolution dose calculations for simpliﬁed and ideal photon beams. A comparison to the measured data was not used because this would require additional photon beam modeling for clinical linear accelerators. In reality, the calculated dose may be more strongly inﬂuenced by the parameters describing clinical photon beams, for example, the photon beam spectrum, off-axis dose ratio or horn factor , and off-axis softening

photon spectrum change across the ﬁeld , etc. Thus, the dose errors due to the kernel tilting and kernel hardening may be disguised by inaccurate beam modeling.

Our composite kernel tilting and kernel hardening correction is abbreviated as the ‘‘KT-KH’’ method. The kernel hardening correction has also been added to the convolution algorithms with terma and dose divergence corrections. We compared the dose calculated with the composite kernel tilting and hardening corrections to those with other convolution approaches, namely, the following.

- 1 Terma divergence with or without our kernel hardening correction ‘‘TD-KH,’’ or ‘‘TD-NKH’’ methods, respectively .
- 2 Dose divergence with or without our kernel hardening correction ‘‘DD-KH,’’ or ‘‘DD-NKH’’ methods, respectively .
- 3 Kernel tilting without our kernel hardening correction ‘‘KT-NKH’’ method .

The ﬁrst two types of methods can separate the effect of kernel tilting for the polyenergetic photon beams; while the third type of method can separate the effect of kernel hardening for divergent beams. The kernel invariance correction

##### 1734 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1734

TABLE I. Summary of the acronyms used for the kernel invariance corrections for different types of photon beams.

Divergence Polychromaticity Divergence and polychromaticity

Terma divergence correction TD

Component method COMP

Terma divergence with kernel hardening correction TD-KH

Dose divergence correction DD

Non-kernel hardening correction NKH

Dose divergence with kernel hardening correction DD-KH

Kernel tilting correction KT

Kernel hardening correction KH

Kernel tilting with kernel hardening correction KT-KH

methods studied in this work are summarized in Table I with their acronyms.

In comparing the calculated dose, we have deﬁned the dose error as

DE x,y,z „Di x,y,z Dc x,y,z …/Dc x,y,z •100%, 16

where Di(x,y,z) is the dose computed using either of the above three types of methods; Dc(x,y,z) is the dose computed using our composite kernel tilting plus hardening correction. This method of computing the dose error is based on the local dose, thus it may magnify the errors at smaller dose magnitude relative to the dose maximum at the central axis.

We have also computed the locations of the isodose curves based on the dose proﬁles at clinically relevant depths, such as at a depth of 15 cm. The dose proﬁles were normalized to the central axis value to obtain the relative dose expressed in percentages. The lateral positions of the 70%–90% isodose lines were computed for different convolution methods.

Open ﬁelds with SSDs of 60, 80, and 100 cm, ﬁeld sizes of 10 10–40 40 cm2, including asymmetric collimator

![image 5](1997_images/imageFile5.png)

FIG. 3. Representation of the tilted kernels of 6 MeV photons in a water phantom. The three kernels from left to right have rotation angles of 0°, 7°, and 15°, respectively, to the central axis of the photon beam. The kernel values are normalized to the relative energy per solid angle per radius. The kernel contours from the outside to the inner kernel are at 0.0001, 0.001, 0.01, 0.05, and 0.1 sr 1 cm 1.

settings and photon energies of 6, 10, and 18 MV were studied. Central axis depth doses and dose proﬁles at dmax, 10, 15, 20, and 30 cm depths were calculated in a phantom of 50 cm in depth. The dose errors as well as isodose curve shift were calculated from the dose distributions.

#### III. RESULTS AND DISCUSSION

A. Divergent monoenergetic beams

Figure 3 shows the rotation of the photon dose kernels of a monoenergetic 6 MeV divergent photon beam. From left to

![image 6](1997_images/imageFile6.png)

FIG. 4. A comparison of the central axis depth dose calculated from three beam divergence correction methods. A 20 20 cm2 ﬁeld ﬁeld size deﬁned at 50 cm SSD of a monoenergetic 6 MeV photon beam was used. a Central axis depth dose absolute dose per unit ﬂuence calculated with the terma divergence correction ‘‘TD’’ , dose divergence correction ‘‘DD’’ , and kernel tilting correction ‘‘KT’’ methods. The factor of ‘‘1.6E-10’’ is used to convert MeV/g to Gy. b The central axis dose ratios of the convolution versus Monte Carlo calculations.

##### 1735 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1735

![image 7](1997_images/imageFile7.png)

- FIG. 5. Comparison of the dose proﬁles at a depth of 15 cm calculated from three beam divergence correction methods. A 20 20 cm2 ﬁeld ﬁeld size deﬁned at the SSD of 50 cm of a monoenergetic 6 MeV photon beam was used. a Dose proﬁles absolute dose per unit ﬂuence calculated with the terma divergence correction ‘‘TD’’ , dose divergence correction ‘‘DD’’ , and kernel tilting correction ‘‘KT’’ methods; b Dose ratio proﬁles of the convolution calculation to Monte Carlo results.

right, the three dose kernels represent 0°, 7°, and 15° tilting angles, respectively, to the central axis of the photon beam. The kernel isodose contours were computed using the kernel tilting correction algorithm for each individual pencil beams. The total energy in each kernels were calculated and found to agree within 1.0% among each other, which shows energy conservation in the tilted kernels. The shape of the kernel is distorted slightly at higher tilting angles because the kernel was calculated in rectilinear voxels with a spatial resolution of 0.5 0.5 0.5 cm3.

Figures 4 and 5 compare the dose calculated from the terma divergence correction ‘‘TD’’ , dose divergence correction ‘‘DD’’ , and our kernel tilting correction ‘‘KT’’ methods to the Monte Carlo simulation ‘‘MCS’’ results. The convolution and Monte Carlo simulation computed dose

absolute dose per unit ﬂuence were normalized to the ﬂuence at the central axis of the phantom surface. A monoenergetic 6 MeV photon beam with ﬁeld size of 20 20 cm2 and a SSD of 50 cm was used to demonstrate a case of a highly divergent ﬁeld. Figure 4 a shows the central axis depth dose from the three convolution methods. Figure 4 b shows the dose ratios of the convolution calculation to the Monte Carlo results along the central axis. Dose proﬁles and the corresponding dose ratios at a depth of 20 cm in the

water phantom 50 cm in total depth are shown in Fig. 5 a and Fig. 5 b . The excellent agreement between the convolution calculation with our kernel tilting correction and the Monte Carlo results is shown by Figs. 4 b and 5 b .

Figure 4 b shows that the terma divergence correction gives an overestimation of the central axis dose, which is caused by the kernels surrounding the central axis being tilted away toward the photon source. The tilted kernels contribute less than vertical kernels to the dose along the central axis, because the kernel energy is more forward distributed along with the photon incident direction as explained earlier in Sec. II A for Fig. 2 . The dose divergence correction underestimates the dose along the central axis because the dose is not exactly distributed as an inverse square falloff from the photon source. Both the terma divergence and dose divergence methods calculate the dose at the beam edge inaccurately to only about 50%–70% Fig. 5 b of the correct values. The beam divergence effect is more signiﬁcant here because the dose outside the ﬁeld edge is mostly contributed by kernels with larger tilting angles than those near the central axis. The vertical kernels contribute less than the tilted kernels to the dose outside the beam, which results in the dose underestimation at these locations.

The improved accuracy of our kernel tilting correction was achieved by an increase of the computation time in a factor of 3 compared to the other two divergence corrections. For example, in the central axis dose computation with a phantom size of 50 50 50 cm3 and dose grid of 1 1

1 cm3, the CPU time for the 50-point depth dose on the Silicon Graphics IP22 platform were about 52 s using the terma or dose divergence corrections, and 166 s using the kernel tilting correction. The CPU time for the Monte Carlo simulation was 42 h to achieve 1.0% one standard deviation for the maximum dose at the central axis.

B. Parallel polychromatic beams

Figure 6 a shows the central axis depth dose absolute dose per unit ﬂuence from the convolution component method ‘‘COMP’’ and the effective mean kernel method using the spectrum at the phantom surface with no kernel hardening correction ‘‘NKH’’ . A 10 MV parallel photon beam with a ﬁeld size of 10 10 cm2 was used. Figure 6 b compares the central axis dose computed with and without our kernel hardening correction ‘‘KH’’ and ‘‘NKH’’, respectively , the Monte Carlo simulation ‘‘MCS’’ , and the component method. The dose ratios were computed using the component method computed dose as the normalization factor.

Figure 6 shows if the kernel based on the photon spectrum at the phantom surface is used the data in ‘‘NKH’’ , the dose at greater depths in the phantom will be underestimated. This is caused by using the dose kernel of lower energy at these depths, which results in underestimation of the primary photon dose, thus the total dose, as shown by Hoban et al.10,15 The amount of dose error is consistent with results reported previously.10,14,15 An excellent agreement among

##### 1736 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1736

![image 8](1997_images/imageFile8.png)

- FIG. 6. A comparison of the central axis depth dose calculation for the beam hardening effect. A 10 10 cm2 ﬁeld of a parallel polychromatic 10 MV photon beam was used. a The central axis depth dose absolute dose per unit ﬂuence computed by the convolution component method ‘‘COMP’’ and the effective mean kernel method with no kernel hardening correction

‘‘NKH’’ ; b central axis dose ratios of the dose from the non-kernel hardening correction ‘‘NKH’’ , kernel hardening correction method

‘‘KH’’ , and Monte Carlo simulation ‘‘MCS’’ relative to that from the convolution component method.

the component method, kernel hardening correction, and Monte Carlo simulation results can be observed.

To compute the 50-point depth dose, the CPU time of the effective mean kernel method with and without the kernelhardening correction were 64 and 48 s, respectively. The CPU time of the component method and the Monte Carlo simulation with 1.0% one standard deviation at the maximum dose were 800 s and 31 h, respectively. Although the kernel hardening calculation takes about 50% longer, it is much more efﬁcient than the component method without sacriﬁcing the calculation accuracy.

Our kernel hardening correction directly addresses the kernel variation with a photon spectrum, thus the dose calculation can be carried out in a straightforward fashion. This advantage makes it more applicable to account for any spectrum shift occurring in the treatment volume, such as those due to off-axis softening, and physical wedges, etc. This approach is signiﬁcantly different than the previous beam hardening corrections,9,10,15 which rely on correction factors for the calculated dose. In the method proposed by Papanikolaou et al., the correction factors were found by ﬁtting the dose errors with the depth along the central axis. These correction

![image 9](1997_images/imageFile9.png)

FIG. 7. A comparison of the convolution calculated dose for a divergent and polychromatic 10 MV photon beam. The dose computed from the following methods are normalized to the dose with our kernel tilting and kernel hardening corrections: 1 Terma divergence with and without our kernel hardening correction ‘‘TD-KH,’’ and ‘‘TD-NKH,’’ respectively ; 2 the dose divergence with and without our kernel hardening correction ‘‘DD-KH,’’ ‘‘DD-NKH,’’ respectively ; 3 our kernel tilting without a kernel hardening correction ‘‘KT-NKH’’ . The ﬁeld size is 30 30 cm2 with a SSD of 100 cm. a The dose ratios along the central axis; b the dose ratios along the beam proﬁle 15 cm deep in the phantom.

factors may have not been accurate for other beam energies or geometries used to obtain the correction factors. Also as noted by Hoban et al., because the effect of beam hardening is magniﬁed for smaller ﬁeld sizes, the correction factors, which are only depth dependent, may need to be regenerated for other treatment geometries as well. Hoban et al.10 has used the kerma-to-terma ratio as correction factors to compute the primary photon dose. Yet the scattered dose could not be calculated accurately using this correction method.15 In a later work,15 he addressed this problem by separating the primary and scattered dose calculations using different dose kernels. Yet this method requires two rounds of convolution operations, as well as separate calculations and storage for both the primary and scattered dose kernels. In addition, this method may need to be tested further for divergent photon beams, and other treatment situations such as those with the presence of wedges.

C. Divergent and polychromatic beams

The results from the convolution calculations with our composite kernel tilting plus hardening correction have been

##### 1737 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1737

compared to the data from the Monte Carlo simulation. Excellent agreement between the convolution calculation and Monte Carlo results were shown, similar to what Figs. 4, 5, and 6 have demonstrated. Figures 7 a and 7 b show compared to our composite kernel tilting and kernel hardening correction ‘‘KT-KH’’ , results from ﬁve other convolution methods.

- 1 Terma divergence with and without our kernel hardening correction ‘‘TD-KH,’’ and ‘‘TD-NKH,’’ respectively .
- 2 Dose divergence with and without our kernel hardening correction ‘‘DD-KH,’’ and ‘‘DD-NKH,’’ respectively .
- 3 Our kernel tilting without the kernel hardening correction ‘‘KT-NKH’’ .

A polyenergetic divergent 10 MV photon beam was used in the comparison with a ﬁeld size of 30 30 cm2 and a SSD of 100 cm. The dose ratios of Fig. 7 were computed using the dose from our ‘‘KT-KH’’ method as the normalization factor. Figure 7 a shows the dose ratios along the central axis; Fig. 7 b shows the dose ratios along the beam proﬁle 15 cm deep in the phantom.

The results show that the ‘‘TD-NKH’’ or ‘‘DD-NKH’’ methods give an overestimation or underestimation of dose values, respectively, along the central axis. The dose ratios change almost linearly with the depth. Both methods give an underestimation of the dose near the beam penumbra region. These results are similar to those of Figs. 4 and 5. The ‘‘KTNKH’’ gives an underestimation of the dose along the central axis, yet the dose ratio changes little beyond the depth of 15 cm, rather than decreasing linearly with depth, which is shown by Fig. 6 for a parallel photon beam. This could be caused by the divergence of the beam, as the amount of scattered dose contributed to the total dose is increased with the depth due to the larger scatter volume. The effect of the primary dose and scattered dose on the beam hardening effect has been discussed by Hoban et al.15 The dose ratio of the ‘‘KT-NKH’’ method does not change signiﬁcantly with lateral distance in the bulk of the ﬁeld, yet increases slightly outside the ﬁeld edge. When the kernel hardening correction is added to the terma or dose divergence correction, the dose ratios increases slightly for the two divergence correction methods, due to the correction for the kernel hardening effect. Therefore, the kernel hardening correction, in fact, increases the error of the terma divergence method, while it reduces the error of the dose divergence method. In other words, the kernel hardening correction is recommended for the dose divergence correction, but not for the terma divergence correction.

The computation time of the ‘‘TD-NKH’’ or ‘‘DDNKH’’ , ‘‘KT-NKH,’’ and our ‘‘KT-KH’’ methods were 0.46, 1.39, and 2.70 min, respectively. The computation time of the Monte Carlo simulation was 38 h. The ‘‘KT-KH’’ method is about six times longer than the terma or dose divergence correction methods, yet it can be used to obtain accurate dose calculation for any treatment ﬁelds with greatly improved efﬁciency than the Monte Carlo simulation.

- TABLE II. Dose errors % at a depth of 15 cm along the central axis for the terma divergence with the kernel hardening correction method ‘‘TD-KH’’ compared to our kernel tilting and kernel hardening correction method

‘‘KT-KH’’ . a Dose errors at various photon energies with 100 cm SSD; b dose errors at various SSDs with 10 MV photon energy.

Field width cm

Photon energy MV 6 10 18

- a 10 1.81 2.02 2.73 20 3.44 3.29 3.58 30 4.44 4.03 4.03 40 5.01 4.86 4.29

Field width cm

SSD cm 60 80 100

- b 10 3.39 2.52 2.02 20 5.48 4.13 3.29 30 6.57 4.99 4.03 40 7.20 5.54 4.86
- TABLE III. Dose errors % at a depth of 15 cm along the central axis for the dose divergence with the kernel hardening correction method ‘‘DD-KH’’ compared to our kernel tilting and kernel hardening correction method

### 1. Dose error along the central axis

Figure 7 a shows that the magnitude of the dose error due to using a nontilted dose kernel increases with depth along the central axis. Thus, the maximum absolute dose error should be at the bottom of the phantom. To estimate the dose error along the central axis, we have chosen 15 cm as a more clinically relevant depth for evaluating the dose errors.

Table II–Table IV list the dose errors at a depth of 15 cm along the central axis for the three convolution methods: 1 terma divergence with our kernel hardening correction

‘‘TD-KH’’ ; 2 dose divergence with our kernel hardening correction ‘‘DD-KH’’ ; and 3 kernel tilting without our hardening correction ‘‘KT-NKH’’ .

The dose errors were relative to the dose with our kernel hardening and kernel tilting correction see Eq. 16 . The

‘‘KT-KH’’ . a Dose errors at various photon energies with 100 cm SSD; b dose errors at various SSDs with 10 MV photon energy.

Field width cm

Photon energy MV 6 10 18

- a 10 1.31 1.04 0.82 20 0.90 0.65 0.47 30 0.30 0.22 0.18 40 0.08 0.49 0.04

Field width cm

SSD cm 60 80 100

- b 10 1.59 1.30 1.04 20 0.91 0.76 0.65 30 0.26 0.27 0.22 40 0.18 0.16 0.49

##### 1738 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1738

TABLE IV. Dose errors % at a depth of 15 cm along the central axis for the kernel tilting without the hardening correction method ‘‘KT-NKH’’ compared to our kernel tilting and kernel hardening correction method ‘‘KTKH’’ . a Dose errors at various photon energies with 100 cm SSD; b dose errors at various SSDs with 10 MV photon energy.

Photon energy MV 6 10 18

Field width cm

- a 10 1.78 1.71 0.70 20 0.97 0.90 0.44 30 0.59 0.43 0.32 40 0.40 0.25 0.25

Field width cm

SSD cm 60 80 100

- b 10 1.68 1.78 1.78 20 0.95 0.96 0.97 30 0.55 0.60 0.59 40 0.44 0.39 0.40

ﬁelds of 10 10–40 40 cm2 deﬁned at the SAD with a SSD of 60, 80, and 100 cm at 6, 10, and 18 MV beam energies were studied.

- Table II shows that the ‘‘TD-KH’’ method gives more than 3.0% dose error for ﬁelds larger than 10 10 cm2 with a SSD shorter than 80 cm. The positive dose error indicates an overestimation of the dose value by this method. The dose error does not change signiﬁcantly with the photon beam energies, yet it increases almost linearly with the ﬁeld width, and inversely increases with the SSD due to a larger extent of beam divergence. The effect of a shorter SSD or a larger ﬁeld size on beam divergence is equivalent. The conclusion agrees with the results from Ahnesjo¨,7 who studied divergent ﬁelds from the cobalt-60 source with 16 cm diam and a 50, 80, and 100 cm SSD. The dose errors along the central axis are slightly higher than what Sharpe et al.12 estimated for divergent and monoenergetic 2, 6, and 10 MeV photon sources. They also have found that the dose errors at the beam penumbra could be as high as 10%–30%, which are consistent with our results. The effect of the penumbra dose error on the isodose curve shift will be discussed later.
- Table III shows that the magnitude of the dose error is less than 2.0% for the ‘‘DD-KH’’ method in all the ﬁelds listed. An additional calculation on the 5 5 cm2 ﬁeld also conﬁrmed the same conclusion. Unlike the ‘‘TD-KH’’ method, the magnitude of dose error for the ‘‘DD-KH’’ method does not increase with the extent of beam divergence. The error is larger for smaller ﬁelds with a lower photon energy and a shorter SSD. Thus, this method seems to work better for a higher-energy photon beam with larger ﬁeld sizes. The data of Tables II and III were calculated at a depth of 15 cm along the central axis. Because the dose error increases with depth for both methods, its magnitude will be approximately doubled at the depth of 30 cm. In this case, the ‘‘DD-KH’’ method could introduce more than 3.0% error for the ﬁelds equal to or smaller than 10 10 cm2.
- Table IV shows that the absolute dose error is less than
- TABLE V. The 90% isodose curve shift cm for the terma divergence with the kernel hardening correction method ‘‘TD-KH’’ compared to our kernel tilting and kernel hardening correction method ‘‘KT-KH’’ . Data are based on the dose proﬁle at a depth of 15 cm, 100 cm SSD, normalized to 100% at the central axis. The ﬁeld SSD is 100 cm.

Field width cm

Photon energy MV 6 10 18

10 0.17 0.13 0.13 20 0.91 0.70 0.41 30 1.46 1.45 0.85 40 1.94 1.99 1.49

- TABLE VI. The 90% isodose curve shift cm for the dose divergence correction with the kernel hardening correction method ‘‘TD-KH’’ compared to the kernel tilting and kernel hardening correction method ‘‘KT-KH’’ . Data are based on the dose proﬁle at a depth of 15 cm, normalized to 100% at the central axis. The ﬁeld SSD is 100 cm.
- 2.0% for the ‘‘KT-NKH’’ method. The magnitude of the dose error is larger at lower photon energy, because the beam hardening effect is more prominent for a lower-energy photon beam. The larger ﬁeld size reduces the magnitude of the dose error, which is caused by increased phantom scatter in the larger ﬁelds, as has been shown by Hoban et al.15 The SSD does not cause a signiﬁcant amount of change on the dose error, which agrees with results from Papanikolaou et al.9 Further dose calculations at other depths and ﬁeld sizes showed that the absolute dose error is about 2.0%–
- 3.0% at 30 cm depth for the ﬁelds equal to or smaller than 10 10 cm2.

Tables II–IV can be combined to estimate the dose error due to the use of invariant kernels, i.e., the terma or dose divergence correction without an additional kernel hardening correction ‘‘TD-NKH,’’ and ‘‘DD-NKH’’ methods, respectively . The magnitude of the dose error for the ‘‘TD-NKH’’ method will be reduced from that for the ‘‘TD-KH’’ method

Table II if the kernel hardening correction is not used, while the opposite trend occurs for the ‘‘DD-NKH’’ method, as has been shown by Figs. 7 a and 7 b . Dose calculations have shown that the ‘‘DD-NKH’’ method may introduce 2.0%–3.0% dose error for ﬁelds equal to or less than 10

10 cm2. Thus, the kernel hardening correction should be combined with the dose divergence correction for divergent and polychromatic beams.

### 2. Isodose curve shift

Figure 7 b shows that the terma or dose divergence correction methods give a signiﬁcant amount of dose underesti-

Field width cm

Photon energy MV 6 10 18

10 0.09 0.08 0.09 20 0.65 0.48 0.31 30 1.18 1.16 0.68 40 1.67 1.72 1.23

##### 1739 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1739

TABLE VII. Central axis dose 50 points computation time min of the termal divergence correction without our kernel hardening correction ‘‘TDNKH’’ , kernel tilting correction with and without our hardening correction

‘‘KT-NKH,’’ and ‘‘KT-KH,’’ respectively . The phantom is 50 50

50 cm3 at a 1 1 1 cm3 dose grid. The kernel resolution is 48 polar angles and 24 radial steps.

Correction methods TD-NKH KT-NKH KT-KH

Field width cm

10 0.38 0.95 1.50 20 0.42 1.33 1.77 30 0.45 1.39 2.70 40 0.46 1.47 2.88

mation at the beam penumbra region. The resulting position shift of the 90% isodose curve has been shown by Tables V and VI for the two methods ‘‘TD-KH’’ and ‘‘DD-KH,’’ respectively . The data are based on dose proﬁles at a depth of 15 cm, normalized to 100% at the central axis. The negative values in the tables indicate the narrowing of the dose region toward the central axis enclosed by the 90% dose line. The position shift is about 1–2 mm for the smallest 10

10 cm2, and 1–2 cm for the larger ﬁelds. In general, the position shift is about 2.0%–5.0% of the ﬁeld width. Dose proﬁles calculated at other depths also have conﬁrmed the same results. These data could be clinically important if critical tissues need to be avoided in the treatment ﬁelds. We have also computed the isodose line shift for the kernel tilting without hardening correction method ‘‘KT-NKH’’ . The results showed that the position of the 90% line was shifted less than 2 mm, caused by the kernel hardening effect. This is because the dose error did not change signiﬁcantly within the bulk of the ﬁeld by using the nonhardening corrected kernel, as shown by Fig. 7 b . Therefore, the isodose curve shift for the terma or dose divergence correction without our kernel hardening correction ‘‘TD-NKH,’’ or ‘‘DD-NKH,’’ respectively will be similar to what Tables V and VI have shown.

### 3. Computation time

Table VII lists the central axis depth dose computation time for the terma divergence correction ‘‘TD-NKH’’ , kernel tilting correction with and without our kernel hardening correction methods ‘‘KT-NKH,’’ and ‘‘KT-KH,’’ respectively . The ﬁelds of 10 10–40 40 cm2 at 10 MV photon energy were used. The depth dose consisted of 50 points, with a dose grid of 1 1 1 cm3 in the phantom. The dose divergence correction method ‘‘DD-NKH’’ has a similar CPU time to the terma divergence correction method. Comparison of the ‘‘KT-NKH’’ and ‘‘KT-KH’’ methods shows that the kernel hardening correction increases CPU time from 50% for smaller ﬁelds to 100% for the largest 40

40 cm2 ﬁeld. A comparison of the ‘‘TD-NKH’’ and ‘‘KTNKH’’ methods shows that the kernel tilting correction increases CPU time more dramatically by about three times. The calculation time for the larger ﬁelds will be particularly longer, due to more intensive computation involved in the

![image 10](1997_images/imageFile10.png)

FIG. 8. A comparison of the convolution calculated dose for an asymmetric ﬁeld of a divergent and polychromatic 10 MV photon beam. The dose computed from the following methods is normalized to the dose with our kernel tilting and kernel hardening corrections: 1 Terma divergence without our kernel hardening correction ‘‘TD-NKH’’ ; 2 dose divergence without our kernel hardening correction ‘‘DD-NKH’’ ; 3 our kernel tilting without our kernel hardening correction ‘‘KT-NKH’’ . The ﬁeld is 15 15 cm2 double asymmetric with both X and Y jaws starting at the central axis and ending at 15 cm off axis. The SSD is 100 cm. The dose ratios along the beam proﬁle 15 cm deep in the phantom are shown.

kernel tilting and hardening correction for more calculation points in a larger volume. Nevertheless, our composite kernel tilting plus hardening correction method ‘‘KT-KH’’ can give the most accurate dose for any treatment ﬁelds; thus it can be applied universally for any treatment planning. If the calculation time is of concern for clinical applications, the alternative convolution algorithm, such as the dose divergence with the kernel hardening correction method ‘‘DDKH’’ method, data shown by Table III may be used to speed up the calculation. Yet the calculation accuracy will be sacriﬁced, thus dose errors more than 2.0% or a signiﬁcant isodose curve shift should be expected for certain treatment ﬁelds or positions.

### 4. Asymmetric ﬁelds and wedged ﬁelds

The above results suggest that the convolution algorithms using invariant kernels have limited applications for certain treatment geometries. When asymmetric ﬁelds are used, the effect of beam divergence can be estimated from those of the symmetric ﬁelds listed by Tables II–IV. Figure 8 shows the dose calculated with the three convolution methods compared to the kernel tilting and hardening corrected dose. Dose ratios at a depth of 15 cm in the phantom are plotted. This ﬁeld is a 15 15 cm2 double asymmetric ﬁeld with both X and Y jaws starting at the central axis and ending at 15 cm off-axis. Further dose calculations in the center of the ﬁeld showed that the dose errors of the three convolution methods are comparable to those of the 15 15 cm2 symmetric ﬁeld. Thus, the ﬁeld size rather than the ﬁeld position can be used to estimate dose errors of the asymmetric ﬁelds. The results also show that for the terma or dose divergence corrections, the dose at the penumbra near the central axis has been overestimated, while the opposite trend occurs for the ﬁeld edge farther away from the central axis. This is again caused

##### 1740 Liu, Mackie, and McCullough: Convolution/superposition dose calculations 1740

![image 11](1997_images/imageFile11.png)

FIG. 9. A comparison of the convolution calculated central axis depth dose in a wedged ﬁeld. A 30° wedge was used with a ﬁeld size of 20 20 cm2, an SSD of 100 cm, and photon energy of 6 MV. a The central axis depth dose

absolute dose per unit ﬂuence with and without the kernel hardening correction ‘‘KT-KH,’’ and ‘‘KT-NKH,’’ respectively ; b dose error of the ‘‘KT-NKH’’ method compared to the ‘‘KT-KH’’ method.

by use of a nontilted kernel, whose effect is magniﬁed at the beam boundary, as has been explained for Fig. 5 b . Therefore, the isodose lines on both sides of the ﬁeld will be shifted using these two divergence corrections.

Although kernel hardening causes less dose error for open ﬁelds than kernel tilting, as shown by Table IV, the correction for kernel hardening may still be important for ﬁelds with physical wedges or other signiﬁcant beam modiﬁers, which could introduce extra beam hardening for the polychromatic photon beams. For example, Fig. 9 shows the comparison of the calculated dose with and without kernel hardening correction for a 6 MV, 20 20 cm2 ﬁeld with a 30° wedge. This ﬁgure shows that without kernel hardening correction, the depth dose appears to be from a lower-energy spectrum, with an overestimation of the buildup dose and an underestimation of the dose maximum by about 3%. This error needs to be accounted for in the absolute dose calculation, such as in computing wedge factors or monitor units.

#### IV. SUMMARY

Kernel tilting and a kernel hardening correction methods have been developed for the collapsed cone based convolution algorithm. The accuracy of the new correction approaches has been veriﬁed by Monte Carlo simulation, and

compared to the previous correction methods. Our results show that the kernel tilting correction is more accurate than the existing terma or dose divergence correction approaches, yet it increases computation time by approximately a factor of 3. The effective mean kernel method with our kernel hardening correction is as accurate as the component method. This correction takes 50%–100% longer than the method with no hardening correction, yet it is about ﬁve to ten times faster depending on the number of spectrum bins than the component method. The combined kernel tilting plus hardening correction method is as accurate as Monte Carlo simulation, yet with greatly improved computation efﬁciency.

Based on the central axis depth dose at the depth of 15 cm, the terma divergence correction could cause more than 3.0% dose error for ﬁelds larger than 10 10 cm2 with a SSD shorter than 80 cm. The dose error increases with the extent of beam divergence. The dose divergence correction with an additional kernel hardening correction causes less than 2.0% dose error for most of the ﬁelds. Yet without the kernel hardening correction, the dose error could still be more than 2.0% for ﬁelds smaller than 10 10 cm2. The kernel hardening effect is less signiﬁcant than the kernel tilting effect for clinical divergent and polychromatic photon beams. The effective mean kernel method without a kernel hardening correction causes less than 2.0% dose error for most of the ﬁelds, yet the dose error increases for smaller ﬁelds or lower photon energy. The dose error for the above methods also increases with the depth in the phantom.

Based on the dose proﬁle at a depth of 15 cm, the 90% isodose line shift toward the central axis about 2%–5% of the ﬁeld width for both the terma and dose divergence correction methods. The kernel hardening does not change signiﬁcantly for the 90% isodose line position. The kernel hardening correction could be important when the beam hardening is more prominent, such as in case of using physical wedges.

The existing convolution methods using invariant kernels are applicable only for certain limited treatment conﬁgurations. The kernel tilting and hardening correction we have proposed can be applied universally to clinical divergent and polychromatic photon beams. The increased computation time for the more sophisticated corrections may be justiﬁed by improved calculation accuracy, and the timing difference can be reduced by using advanced faster computers.
