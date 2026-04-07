/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "decayingTurbulenceFvPatchVectorField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "ListListOps.H"
#include "PstreamReduceOps.H"
#include "OFstream.H"
#include "IFstream.H"
#include "UOPstream.H"
#include <chrono>
#include <ctime>
#include <vector>
#include <immintrin.h>



#define USE_LOCALFILE_ false
#if USE_LOCALFILE_

    extern "C" 
    {
            __m256d _ZGVdN4v_gnuexp_avx2(__m256d);
            __m256d _ZGVdN4vv_gnupow_avx2(__m256d, __m256d);
            __m256d _ZGVdN4v_gnulog_avx2(__m256d);
    }

        static inline __m256d vec256_expd(__m256d x) 
        {
            return _ZGVdN4v_gnuexp_avx2(x);
        }
        static inline __m256d vec256_powd(__m256d x, __m256d y) 
        {
            return _ZGVdN4vv_gnupow_avx2(x, y);
        }
        static inline __m256d vec256_logd(__m256d x) 
        {
            return _ZGVdN4v_gnulog_avx2(x);
        }

#else

        extern __m256d vec256_expd(__m256d) asm("_ZGVdN4v_exp");
        extern __m256d vec256_powd(__m256d, __m256d) asm("_ZGVdN4vv_pow");
        extern __m256d vec256_logd(__m256d) asm("_ZGVdN4v_log");

#endif


Foam::Random ranGen(Foam::label(time(0)));

const Foam::scalar OVERLAP = 0.3;

const Foam::label NUM_VORT = 10;

inline Foam::scalar lspot(Foam::scalar l)
{
    return 3*l;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::decayingTurbulenceFvPatchVectorField::t() const
{
    return db().time().userTimeValue();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::decayingTurbulenceFvPatchVectorField::decayingTurbulenceFvPatchVectorField
(
    const fvPatch& p, 
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchField<vector>(p, iF),
    perturb_(0),
    nVortField_(p.size()),

    LField_      (p.size()),
    refField_    (p.size()),
    Lund_        (),
    RField_      (p.size()),
    R_0           (),
    R_2           (),

    mapperPtr_(NULL),

    curTimeIndex_(-1),
    ind_         (2),
    direction_   (1),
    vortons_     (),
    vortonsList_ ()
{
    //Info << "NULL constructor " << this->dimensionedInternalField().name() << endl;
}

Foam::decayingTurbulenceFvPatchVectorField::decayingTurbulenceFvPatchVectorField
(
    const decayingTurbulenceFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    perturb_(ptf.perturb_),
    nVortField_(mapper(ptf.nVortField_)),
    LField_(mapper(ptf.LField_)),
    refField_(mapper(ptf.refField_)),
    Lund_(mapper(ptf.Lund_)),
    RField_(mapper(ptf.RField_)),
    R_0(mapper(ptf.R_0)),
    R_2(mapper(ptf.R_2)),
//    data_(ptf.data_),
//    fieldData_(mapper(ptf.fieldData_)),
    mapperPtr_(NULL),
    curTimeIndex_(-1),
    ind_(ptf.ind_),
    direction_(ptf.direction_),
    vortons_(ptf.vortons_)
{

    //Info << "mapper constructor " << this->dimensionedInternalField().name() << endl;
    //Info << "mapper constructor (no field info)"<< endl;
}

Foam::decayingTurbulenceFvPatchVectorField::decayingTurbulenceFvPatchVectorField
(
    const fvPatch& p, 
    const DimensionedField<vector, volMesh>& iF, 
    const dictionary& dict
)
:

    fixedValueFvPatchField<vector>(p, iF),
    perturb_(dict.lookupOrDefault("perturb", 1e-5)),
    nVortField_  (p.size(),pTraits<scalar>::zero),
    LField_      (p.size(),pTraits<scalar>::zero),
    refField_    (p.size(),pTraits<vector>::zero),
    Lund_        (p.size(), pTraits<tensor>::zero),
    RField_      (p.size(),pTraits<symmTensor>::zero),
    R_0           (p.size(), pTraits<symmTensor>::zero),
    R_2           (p.size(), pTraits<symmTensor>::zero),
    mapperPtr_(NULL),
    curTimeIndex_(-1),
    ind_         (2),
    direction_   (readScalar(dict.lookup("direction")))
{
    //Info << "dict constructor " << this->dimensionedInternalField().name() << endl;
    if (dict.found("vortons"))
    {
        vortons_ = SLList<decayingVorton>(dict.lookup("vortons"));
    }


    if (Pstream::master())
    {
        fileName inputFile(db().time().path()/db().time().timeName()/+"vortons_"+this->internalField().name());
        IFstream os2(inputFile);

        if (os2.opened())
        {
            word name;
            os2.read(name);
            if (name=="vortons")
            {
                Info << "found vortons file: "<<name << endl;
                os2 >> vortons_;
            }
        }
        else
        {
            {
                Info << "didn't find vortons file"<< endl;
            }
        }

        int idx=0;
        for (SLList<decayingVorton>::iterator it = vortons_.begin(); 
            it != vortons_.end(); 
            ++it
            )
        {
            this->vortonsList_.append
            (
                it().length(),
                it().location().x(),
                it().location().y(),
                it().location().z(),
                it().omega().x(),
                it().omega().y(),
                it().omega().z(),
                it().velocity().x(),
                it().velocity().y(),
                it().velocity().z(),
                it().xmax()
            );
        }
    }
    this->vortonsList_.reverse();
    Pstream::scatter(vortons_);
    Pstream::scatter(vortonsList_);

//Determine the process that adheres to this boundary condition
//Determine the process that will compute the vorton in doUpdate()
    List<label> nPatchesPerProc(Pstream::nProcs());
    nPatchesPerProc[Pstream::myProcNo()]=this->size();
    Pstream::gatherList(nPatchesPerProc);
    List<bool> calculatorList(Pstream::nProcs(),false);
    this->activeProcsNo.resize(0);
    if(Pstream::master())
    {
        //Pout<<nPatchesPerProc<<endl;

        this->activeProcs.resize(Pstream::nProcs(),false);
        for(label i=0;i<nPatchesPerProc.size();i++)
        {
            if(nPatchesPerProc[i]>0)
            {
                this->activeProcs[i]=true;
                this->activeProcsNo.append(i);
            }
        }

        for(int i=0;i<nPatchesPerProc.size();i++)
        {
            if(nPatchesPerProc[i]>0)
            {
                calculatorList[i]=true;
                break;
            }
        }
    }
    Pstream::scatter(this->activeProcs);
    Pstream::scatter(this->activeProcsNo);
    Pstream::scatter(calculatorList);
    this->calculator = calculatorList[Pstream::myProcNo()];
    //Pout<<this->activeProcs<<" "
    //<<this->calculator<<endl;
    //std::exit(0);


    //Fills  LField_, refField_, RField_
    readInletData();



    // debug: write the interpolated source field if required.
    if (dict.lookupOrDefault("writeSourceFields",false)==true)
    {
        writeSourceFields();
    }

    R_0= RField_;
    R_2= RField_;
    if (dict.found("R"))
    {
        R_0 = Field<symmTensor>("R", dict, p.size());
        //R_2 = Field<symmTensor>("R", dict, p.size());
        R_2 = R_0;
    }


    if (dict.found("value"))
        fixedValueFvPatchField<vector>::operator==(Field<vector>("value", dict, p.size()));
    else
        fixedValueFvPatchField<vector>::operator==(refField_);

    forAll(RField_, I)
    {
        if ((RField_[I].xx() < 0) || (RField_[I].yy() < 0) || (RField_[I].zz() < 0))
        FatalErrorIn("decayingTurbulenceFvPatchVectorField::")<< "Some RMS are negative in R"<<abort(FatalError);
    }
    
    bool bError = false;
    bool bRobustLund = dict.lookupOrDefault("robustLundTransformation",false);

    forAll(RField_,i)
    {
        if (RField_[i].component(symmTensor::XX)<=0.0)
        {
            Info << "Found a negative or 0 Re Stress in XX" << endl;
            bError=true;
            Lund_[i]=pTraits<tensor>::I;
        }
    }
    if (!bRobustLund and !bError)
    {
        Info << "Standard Lund transformation algorithm applied." << endl;
        Lund_.replace(tensor::XX, sqrt(RField_.component(symmTensor::XX)));
        Lund_.replace(tensor::YX, RField_.component(symmTensor::XY)/Lund_.component(tensor::XX));
        Lund_.replace(tensor::ZX, RField_.component(symmTensor::XZ)/Lund_.component(tensor::XX));
        Lund_.replace(tensor::YY, sqrt(RField_.component(symmTensor::YY)-sqr(Lund_.component(tensor::YX))));
        Lund_.replace(tensor::ZY, (RField_.component(symmTensor::YZ) - Lund_.component(tensor::YX)*Lund_.component(tensor::ZX) )/Lund_.component(tensor::YY));
        Lund_.replace(tensor::ZZ, sqrt(RField_.component(symmTensor::ZZ) - sqr(Lund_.component(tensor::ZX))-sqr(Lund_.component(tensor::ZY))));
    }
    else if (bRobustLund and !bError)
    {
        Info << "Robust Lund transformation algorithm applied." << endl;
        forAll(Lund_,i)
        {
            bool errorFound = false;
            scalar a11 = sqrt(RField_[i][0]);
            scalar a21 = RField_[i][1]/a11;
            scalar a31 = RField_[i][2]/a11;

            if (RField_[i][3]<=sqr(a21))  // test if a22 exists (risk of sqrt a negative number)
            {
                errorFound = true;
            };
            if (errorFound==false) // test if a32 exists (a22 must be different than zero)
            {
                scalar a22 = sqrt(RField_[i][3]-sqr(a21));
                if (a22==0.0)
                {
                    errorFound = true;
                };
            };
            if (errorFound==false) // test if a33 exists (risk of sqrt a negative number)
            {
                scalar a22 = sqrt(RField_[i][3]-sqr(a21));
                scalar a32 = (RField_[i][4]-a21*a31)/a22;
                if (RField_[i][5]<(sqr(a31)+sqr(a32)))
                {
                    errorFound = true;
                };
            };

            if (errorFound==true)
            {
                Lund_[i][0] = sqrt(RField_[i][0]);  //xx
                Lund_[i][4] = sqrt(RField_[i][3]);  //yy
                Lund_[i][8] = sqrt(RField_[i][5]);  //zz
            }
            else
            {
                Lund_[i][0] = sqrt(RField_[i][0]);  //xx
                Lund_[i][3] = RField_[i][1]/Lund_[i][0];  //yx
                Lund_[i][4] = sqrt(RField_[i][3]-sqr(Lund_[i][3]));  //yy
                Lund_[i][6] = RField_[i][2]/Lund_[i][0];  //zx
                Lund_[i][7] = (RField_[i][4]-Lund_[i][3]*Lund_[i][6])/Lund_[i][4];  //zy
                Lund_[i][8] = sqrt(RField_[i][5]-sqr(Lund_[i][6])-sqr(Lund_[i][7]));  //zz
            };

        };
    }else
    {
        Lund_=pTraits<tensor>::I;
    }

    // debug: write the interpolated source field if required.
    if (dict.lookupOrDefault("writeSourceFields",false)==true)
    {
        fileName rootPath(this->db().time().constant()/"boundaryData"/this->patch().name());
        OFstream(rootPath/"LundPatch")() << Lund_;
    }

    if (dict.found("ind"))
        ind_ = readScalar(dict.lookup("ind"));

    const scalarField& sf = patch().magSf();
    
    int numsf = 0;
    
    forAll(sf, I)
    {
        if (sf[I] > LField_[I]*LField_[I])
	    numsf++;
    }
    
    if (numsf > 0)
        Info<<"Warning: there are "<<numsf<<" inlet cells (out of "<<patch().size()<<") where the integral length is smaller than the cell size."<<endl;



}

Foam::decayingTurbulenceFvPatchVectorField::decayingTurbulenceFvPatchVectorField
(
    const decayingTurbulenceFvPatchVectorField& ptf, 
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchField<vector>(ptf, iF),
    perturb_(ptf.perturb_),

    nVortField_  (ptf.nVortField_),
    LField_      (ptf.LField_),
    refField_    (ptf.refField_),
    Lund_        (ptf.Lund_),
    RField_      (ptf.RField_),
    R_0           (ptf.R_0),
    R_2           (ptf.R_2),
    mapperPtr_(NULL),
    ind_         (ptf.ind_),
    direction_   (ptf.direction_),
    vortons_     (ptf.vortons_),
    vortonsList_ (ptf.vortonsList_)
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::decayingTurbulenceFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fixedValueFvPatchVectorField::autoMap(m);
    m(nVortField_, nVortField_);
    m(LField_, LField_);
    m(refField_, refField_);
    m(Lund_, Lund_);
    m(R_0, R_0);
    m(R_2, R_2);
    m(RField_, RField_);
}

void Foam::decayingTurbulenceFvPatchVectorField::rmap(const fvPatchField<vector>& ptf, const labelList& addr)
{
    //Info << "rmap " << this->dimensionedInternalField().name() << endl;
    //Info << "rmap " << endl;
    fixedValueFvPatchField<vector>::rmap(ptf, addr);

    const decayingTurbulenceFvPatchVectorField& tiptf = refCast<const decayingTurbulenceFvPatchVectorField>(ptf);

    LField_.rmap(tiptf.LField_, addr);
    refField_.rmap(tiptf.refField_, addr);
    RField_.rmap(tiptf.RField_, addr);
    R_0.rmap(tiptf.R_0, addr);
    R_2.rmap(tiptf.R_2, addr);
    nVortField_.rmap(tiptf.nVortField_, addr);

    // Clear interpolator
    mapperPtr_.clear();
}

void Foam::decayingTurbulenceFvPatchVectorField::reset
(
    const fvPatchVectorField& ptf
)
{
    fixedValueFvPatchVectorField::reset(ptf);

    const decayingTurbulenceFvPatchVectorField& tiptf =
        refCast<const decayingTurbulenceFvPatchVectorField>(ptf);

    LField_.reset(tiptf.LField_);
    refField_.reset(tiptf.refField_);
    RField_.reset(tiptf.RField_);
    R_0.reset(tiptf.R_0);
    R_2.reset(tiptf.R_2);
    nVortField_.reset(tiptf.nVortField_);
}

void Foam::decayingTurbulenceFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if (curTimeIndex_ != this->db().time().timeIndex())
    {
        doFastUpdate();
        curTimeIndex_ = this->db().time().timeIndex();
    }

    fixedValueFvPatchField<vector>::updateCoeffs();
}

void Foam::decayingTurbulenceFvPatchVectorField::write(Ostream& os) const
{

    fvPatchField<vector>::write(os);

    os.writeKeyword("direction")<<direction_<<token::END_STATEMENT<<nl;
    writeEntry(os, "value", *this);
    writeEntry(os, "R", R_0);
    os.writeKeyword("ind")<<ind_<<token::END_STATEMENT<<nl;

    if (Pstream::master())
    {


        this->vortons_.clear();
        for(int i=0;i<this->vortonsList_.currentIdx;i++)
        {
            const scalar length = this->vortonsList_.length(i);
            const vector location = this->vortonsList_.location(i);
            const vector omega = this->vortonsList_.omega(i);
            const vector velocity = this->vortonsList_.velocity(i);
            const scalar xmax = this->vortonsList_.xmax(i);
            this->vortons_.insert(decayingVorton(length, location,omega, velocity, xmax));
        }

        fileName outputFile(db().time().path()/db().time().timeName()/+"vortons_"+this->internalField().name());
        OFstream os2(outputFile);
        os2.writeKeyword("vortons")<<vortons_<<token::END_STATEMENT<<nl;

        if(debug)
        {
            fileName rootPath(this->db().time().timePath());
            OFstream(rootPath/"nVortField")() << nVortField_;

        }
    }
}


void Foam::decayingTurbulenceFvPatchVectorField::readInletData()
{
    // Initialise
    if (mapperPtr_.empty())
    {

        pointIOField samplePoints
        (
            IOobject
            (
                "points",
                this->db().time().constant(),
                "boundaryData"/this->patch().name(),
                this->db(),
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE,
                false
            )
        );

        // Allocate the interpolator
        mapperPtr_.reset
        (
            new pointToPointPlanarInterpolation
            (
                samplePoints,
                 this->patch().patch().faceCentres(),
                perturb_
            )
        );

        // Reread values and interpolate
        vectorIOField ref_
        (
            IOobject
            (
                "ref",
                this->db().time().constant(),
                "boundaryData"
               /this->patch().name(),
                this->db(),
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE,
                false
            )
        );

        // Reread values and interpolate
        IOField<scalar> L_
        (
            IOobject
            (
                "L",
                this->db().time().constant(),
                "boundaryData"
               /this->patch().name(),
                this->db(),
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE,
                false
            )
        );

        // Reread values and interpolate
        IOField<symmTensor> Rs_
        (
            IOobject
            (
                "R",
                this->db().time().constant(),
                "boundaryData"
               /this->patch().name(),
                this->db(),
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE,
                false
            )
        );

        LField_ = mapperPtr_().interpolate(L_);
        refField_ = mapperPtr_().interpolate(ref_);
        RField_ = mapperPtr_().interpolate(Rs_);

    }
}

void Foam::decayingTurbulenceFvPatchVectorField::writeSourceFields()
{
    // example to save data in files with header (not used)
//    IOField<symmTensor> IORField
//    (
//        IOobject
//        (
//            "RPatch_withHeader",
//            this->db().time().constant(),
//            "boundaryData"
//           /this->patch().name(),
//            this->db(),
//            IOobject::NO_READ,
//            IOobject::NO_WRITE,
//            false
//        ),
//        RField_
//    );
//    IORField.write();

    // save data in files without header
    fileName rootPath(this->db().time().constant()/"boundaryData"/this->patch().name());

    OFstream(rootPath/"pointsPatch")() << this->patch().Cf();
    OFstream(rootPath/"RPatch")() << RField_;
    OFstream(rootPath/"LPatch")() << LField_;
    OFstream(rootPath/"refPatch")() << refField_;
}

void Foam::decayingTurbulenceFvPatchVectorField::doUpdate()
{
    //Pout<<"the size of this patch is:"<<size()<<endl;
    this->doComparisonUpdate();
    return;
auto Start = std::chrono::high_resolution_clock::now();

    //Pout<<"The number of vortons is "<<vortons_.size()<<endl;
    //Pout<<"The number of vortons is "<<vortonsList_.currentIdx<<endl;
    Field<vector>& patchField = *this;
    
    Field<vector> tloc = patch().Cf();
    
    List<List<scalar> > l(Pstream::nProcs());
    List<List<vector> > cf(Pstream::nProcs());
    List<List<vector> > rf(Pstream::nProcs());
    
    l[Pstream::myProcNo()].setSize(LField_.size());
    cf[Pstream::myProcNo()].setSize(tloc.size());
    rf[Pstream::myProcNo()].setSize(refField_.size());
    
    label i = 0;
    forAll(tloc, I)
    {
        l[Pstream::myProcNo()][i]  = LField_[I];
        cf[Pstream::myProcNo()][i] = tloc[I];
        rf[Pstream::myProcNo()][i] = refField_[I];

        ++i;
    }

    //Pstream::gatherList(l);
    //Pstream::gatherList(cf);
    //Pstream::gatherList(rf);
    for(label i=0;i<this->activeProcsNo.size();i++)
    {
        label src = this->activeProcsNo[i];

        List<scalar> datal  =l[Pstream::myProcNo()];
        List<vector> datacf =cf[Pstream::myProcNo()];
        List<vector> datarf =rf[Pstream::myProcNo()];
        this->p2pSend(src,Pstream::masterNo(),datal);
        this->p2pSend(src,Pstream::masterNo(),datacf);
        this->p2pSend(src,Pstream::masterNo(),datarf);
        if(Pstream::master())
        {
            l[src] = datal;
            cf[src] = datacf;
            rf[src] = datarf;
        }
    }


    
    List<scalar> L  = ListListOps::combine<List<scalar> >(l, accessOp<List<scalar> >());
    List<vector> CF = ListListOps::combine<List<vector> >(cf, accessOp<List<vector> >());
    List<vector> RF = ListListOps::combine<List<vector> >(rf, accessOp<List<vector> >());
    
    List<List<decayingVorton> > v(Pstream::nProcs());
    decayingVortonList  vList;

    if (Pstream::master())
    {

        Pout<<"Starting inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;

        // add for optimized function

            // store the vorton index, which will be compared with
            // the new randomly generated vortion 
            // assume that NUM_VORT=10
            std::vector<int> vortons_idx;
            vortons_idx.reserve(this->vortons_.size());

        forAll(CF, I)
        {

            if (L[I] > 0.0)
            {

                scalar x    = CF[I].x();
                scalar ls   = lspot(L[I]);
                scalar ymin = CF[I].y() - L[I];
                scalar zmin = CF[I].z() - L[I];

                // *****************************add for optimized function
                    // This part find the vorton that will be compared with 
                    // the new randomly generated vortion 
                    scalar ymax = CF[I].y() + L[I];
                    scalar zmax = CF[I].z() + L[I];
                    vortons_idx.resize(0);

                    for (int i=0; i<this->vortonsList_.currentIdx;i++)
                    {
                        scalar vortons_y = this->vortonsList_.location_y_[i];
                        scalar vortons_z = this->vortonsList_.location_z_[i];
                        if 
                        (
                            vortons_y<ymax+2*OVERLAP*ls && 
                            vortons_y>ymin-2*OVERLAP*ls && 
                            vortons_z>zmin-2*OVERLAP*ls &&
                            vortons_z<zmax+2*OVERLAP*ls 
                        )
                        {
                            vortons_idx.push_back(i);
                        }
                    }
                List<double> randomy(10);
                List<double> randomz(10);
                randomy[0] = ymin+ranGen.scalar01()*2*L[I];
                randomy[1] = ymin+ranGen.scalar01()*2*L[I];
                randomy[2] = ymin+ranGen.scalar01()*2*L[I];
                randomy[3] = ymin+ranGen.scalar01()*2*L[I];
                randomy[4] = ymin+ranGen.scalar01()*2*L[I];
                randomy[5] = ymin+ranGen.scalar01()*2*L[I];
                randomy[6] = ymin+ranGen.scalar01()*2*L[I];
                randomy[7] = ymin+ranGen.scalar01()*2*L[I];
                randomy[8] = ymin+ranGen.scalar01()*2*L[I];
                randomy[9] = ymin+ranGen.scalar01()*2*L[I];

                randomz[0] = zmin+ranGen.scalar01()*2*L[I];
                randomz[1] = zmin+ranGen.scalar01()*2*L[I];
                randomz[2] = zmin+ranGen.scalar01()*2*L[I];
                randomz[3] = zmin+ranGen.scalar01()*2*L[I];
                randomz[4] = zmin+ranGen.scalar01()*2*L[I];
                randomz[5] = zmin+ranGen.scalar01()*2*L[I];
                randomz[6] = zmin+ranGen.scalar01()*2*L[I];
                randomz[7] = zmin+ranGen.scalar01()*2*L[I];
                randomz[8] = zmin+ranGen.scalar01()*2*L[I];
                randomz[9] = zmin+ranGen.scalar01()*2*L[I];
                // **********************************************************


                // Try 10 vortons, insert the allowed part of vortons
                // Standard version
                List<bool> stdAllowed(10,true);
                List<vector> omegavector(0);
                for (label k = 0; k < NUM_VORT; k++)
                {
                    vector v((direction_ > 0) ? x-ls : x+ls, randomy[k], randomz[k]);
                    bool allowed = true;
                    int y=0;
                    for (SLList<decayingVorton>::const_iterator it = vortons_.begin(); it != vortons_.end(); ++it,y++)
                    {
                        if (mag(v - it().location()) < OVERLAP*ls)
                        {
                            stdAllowed[k] = false;
                            allowed = false;
                            break;
                        }
                    }
                    if (!allowed)
                        continue;
                    else
                    {
                        //
                            vector omg = 2*ranGen.sample01<vector>() - pTraits<vector>::one;
                            omg = omg/mag(omg);
                            omegavector.append(omg) ;
                        vortons_.insert(decayingVorton(L[I], v,omg, RF[I], (direction_ > 0) ? x+ls : x-ls));
                        if(debug)
                        {
                            nVortField_[I]++;
                        }
                    }
                }

                //Optimized version, it assumed that NUM_VORT=10
                List<bool> allowedVector(10,true);
                List<vector> locationList(0);
                List<bool> comparison(45);
                    vector location0((direction_ > 0) ? x-ls : x+ls, randomy[0], randomz[0]);
                    vector location1((direction_ > 0) ? x-ls : x+ls, randomy[1], randomz[1]);
                    vector location2((direction_ > 0) ? x-ls : x+ls, randomy[2], randomz[2]); 
                    vector location3((direction_ > 0) ? x-ls : x+ls, randomy[3], randomz[3]); 
                    vector location4((direction_ > 0) ? x-ls : x+ls, randomy[4], randomz[4]);
                    vector location5((direction_ > 0) ? x-ls : x+ls, randomy[5], randomz[5]);
                    vector location6((direction_ > 0) ? x-ls : x+ls, randomy[6], randomz[6]); 
                    vector location7((direction_ > 0) ? x-ls : x+ls, randomy[7], randomz[7]);
                    vector location8((direction_ > 0) ? x-ls : x+ls, randomy[8], randomz[8]);
                    vector location9((direction_ > 0) ? x-ls : x+ls, randomy[9], randomz[9]);
                    locationList.append(location0);
                    locationList.append(location1);
                    locationList.append(location2);
                    locationList.append(location3);
                    locationList.append(location4);
                    locationList.append(location5);
                    locationList.append(location6);
                    locationList.append(location7);
                    locationList.append(location8);
                    locationList.append(location9);
                    const scalar SqrOverLapLs= OVERLAP*ls*OVERLAP*ls;
                    int k=0;
                    for(int i=0;i<10;i++)
                    {
                        for(int j=0;j<i;j++)
                        {
                            comparison[k] = magSqr(locationList[j]-locationList[i])> SqrOverLapLs;
                            k++;
                        }
                    }

                    //compared with existing vortons
                    //Info<<vortons_idx.size()<<"-"<<vortonsList_.currentIdx<<endl;
                    for (int i = 0; i<vortons_idx.size(); i++)
                    //for (int i = 0; i<vortonsList_.currentIdx; i++)
                    {
                        //const auto vort = vortons_[i].location();
                        const label idx = vortons_idx[i];
                        const scalar vortx = this->vortonsList_.location_x_[idx];
                        const scalar vorty = this->vortonsList_.location_y_[idx];
                        const scalar vortz = this->vortonsList_.location_z_[idx];
                        const vector vort(vortx,vorty,vortz);

                        double d0 = magSqr(location0 - vort);


                        double d1 = magSqr(location1 - vort);
                        double d2 = magSqr(location2 - vort);
                        double d3 = magSqr(location3 - vort);
                        double d4 = magSqr(location4 - vort);
                        double d5 = magSqr(location5 - vort);
                        double d6 = magSqr(location6 - vort);
                        double d7 = magSqr(location7 - vort);
                        double d8 = magSqr(location8 - vort);
                        double d9 = magSqr(location9 - vort);


                        allowedVector[0]=(d0 >= SqrOverLapLs)&&allowedVector[0];
                        allowedVector[1]=(d1 >= SqrOverLapLs)&&allowedVector[1];
                        allowedVector[2]=(d2 >= SqrOverLapLs)&&allowedVector[2];
                        allowedVector[3]=(d3 >= SqrOverLapLs)&&allowedVector[3];
                        allowedVector[4]=(d4 >= SqrOverLapLs)&&allowedVector[4];
                        allowedVector[5]=(d5 >= SqrOverLapLs)&&allowedVector[5];
                        allowedVector[6]=(d6 >= SqrOverLapLs)&&allowedVector[6];
                        allowedVector[7]=(d7 >= SqrOverLapLs)&&allowedVector[7];
                        allowedVector[8]=(d8 >= SqrOverLapLs)&&allowedVector[8];
                        allowedVector[9]=(d9 >= SqrOverLapLs)&&allowedVector[9];
                        int stillLoop = 
                        allowedVector[1]+
                        allowedVector[2]+
                        allowedVector[3]+
                        allowedVector[4]+
                        allowedVector[5]+
                        allowedVector[6]+
                        allowedVector[7]+
                        allowedVector[8]+
                        allowedVector[9]+
                        allowedVector[0];

                        if(stillLoop==0)
                        {
                            break;
                        }
                    }

                    // compared with randomly generated vortons
                    int K =0;
                    for(int i=0;i<10;i++)
                    {
                        bool allowed = allowedVector[i];
                        for(int j=0;j<i;j++)
                        {
                            const bool al = comparison[K]||(allowedVector[j]==false);
                            allowed = allowed&&al;
                            allowedVector[i] = allowed;
                            K++;
                        }
                    }

                    if(stdAllowed!=allowedVector)
                    {
                    FatalErrorInFunction
                    << "The number of newly generated point is not"<< 
                    "the same between List<decayingVortion> and decayingVortionList"<<abort(FatalError);
                    }
                    int j=0;
                    for(int i=0;i<10;i++)
                    {
                        
                        if(allowedVector[i]==true)
                        {
                            vortonsList_.append
                            (
                                L[I],
                                locationList[i].x(),
                                locationList[i].y(),
                                locationList[i].z(),
                                omegavector[j].x(),
                                omegavector[j].y(),
                                omegavector[j].z(),
                                RF[I].x(),
                                RF[I].y(),
                                RF[I].z(),
                                (direction_ > 0) ? x+ls : x-ls
                            );
                            j++;
                        //Info<<"vortionsList.insert"<<x<<"-"<<ls<<endl;
                        }
                    }
                    int a =0;
            }
        }

        Pout<<"The number of vortons is "<<vortons_.size()<<endl;
        Pout<<"The number of vortons is "<<vortonsList_.currentIdx<<endl;

        // Standard
        v[Pstream::myProcNo()].setSize(vortons_.size());
        i = 0;
        for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
        {
            v[Pstream::myProcNo()][i++] = it();
        }

        // Optimized
       vList = vortonsList_;
    }

    //Standard
    Pstream::scatterList(v);

    //Optimized
    //Pstream::scatter(vList);
    for(label i=0;i<this->activeProcsNo.size();i++)
    {
        label src = this->activeProcsNo[i];
        this->p2pSend(Pstream::masterNo(),src,vList);
    }

    //Standard
    List<decayingVorton> V = ListListOps::combine<List<decayingVorton> >(v, accessOp<List<decayingVorton> >());
    
    //Optimized
    Foam::decayingVortonList& VList = vList;
    if (size() > 0)
    {
        Field<vector> turbulent1(refField_.size(), pTraits<vector>::zero);
        Field<vector> turbulent2(refField_.size(), pTraits<vector>::zero);
        forAll(patchField, I)
        {
            vector pt = tloc[I];
            //Standard
            forAll(V, vI)
            {
                const decayingVorton& vorton = V[vI];

                if (mag(vorton.location() - pt) < lspot(vorton.length())) 
                    turbulent1[I] += vorton.velocityAt(pt);
            }

            //forAll(VList, vI)
            for(int i=0;i<VList.currentIdx;i++)
            {

                int idx = VList.currentIdx -1-i;
                if (mag(VList.location(idx) - pt) < lspot(VList.length(idx))) 
                {
                    turbulent2[I] += VList.velocityAt(pt,idx);
                }
            }
        }
/*if(Pstream::myProcNo()==1)
{
Pout<<VList.currentIdx<<endl;
Pout<<VList.length_.size()<<endl;
Pout<<V.size()<<endl;
for(int i=0;i<VList.currentIdx;i++)
{
    int idx = VList.currentIdx-1-i;
    Pout<<VList.currentIdx-V.size()<<endl;
    Pout
    <<V[i].length()-VList.length_[idx]<<" "
    <<V[i].xmax()-VList.xmax_[idx]<<" "
    <<V[i].location().x()-VList.location_x_[idx]<<" "
    <<V[i].location().y()-VList.location_y_[idx]<<" "
    <<V[i].location().z()-VList.location_z_[idx]<<" "
    <<V[i].omega().x()-VList.omega_x_[idx]<<" "
    <<V[i].omega().y()-VList.omega_y_[idx]<<" "
    <<V[i].omega().z()-VList.omega_z_[idx]<<" "
    <<V[i].velocity().x()-VList.velocity_x_[idx]<<" "
    <<V[i].velocity().y()-VList.velocity_y_[idx]<<" "
    <<V[i].velocity().z()-VList.velocity_z_[idx]<<" "
    <<endl;
}
}*/


        if(turbulent1!=turbulent2)
        {
            
            FatalErrorInFunction
            << "turbulent generated by List<decayingVorton> and decayingVortonList is inconsistent"<< 
            abort(FatalError);
        }
            //Info<<turbulent1<<" "<<turbulent2<<endl;
            
        //Standard
        this->R_0 = ((ind_ - 1.0)/ind_)*this->R_0 + (1.0/ind_)*sqr(turbulent1);
        //Optimized
        this->R_2 = ((ind_ - 1.0)/ind_)*this->R_2 + (1.0/ind_)*sqr(turbulent2);


        //Standard
        Field<tensor> C_1(R_0.size(), pTraits<tensor>::zero);
        //Optimized
        Field<tensor> C_2(R_2.size(), pTraits<tensor>::zero);
        
        
            //Info<<C_1<<" "<<C_2<<endl;
            
        //Standard
        forAll(C_1, I)
        {
            C_1[I].xx() = 1.0;
            C_1[I].yy() = 1.0;
            C_1[I].zz() = 1.0;
        }
        //Optimized
        forAll(C_2, I)
        {
            C_2[I].xx() = 1.0;
            C_2[I].yy() = 1.0;
            C_2[I].zz() = 1.0;
        }
        
        //Standard
        forAll(R_0, I)
        {
            scalar D1 = R_0[I].xx();
            //C.XX = 1.0 or 1.0/sqrt(D1);
            if (D1 > 0)
            {
                C_1[I].xx() = 1.0/sqrt(D1);
            }

    
            scalar D2 = R_0[I].xx()*R_0[I].yy() - R_0[I].xy()*R_0[I].xy();
            if (D1 > 0 && D2 > 0)
            {
            	
                C_1[I].yx() = -R_0[I].xy()/sqrt(D1*D2);// or =0
                C_1[I].yy() = sqrt(D1/D2);            // or =1
            }

            scalar D3 = det(R_0[I]);
            if (D2 > 0 && D3 > 0)
            {
                C_1[I].zx() = (R_0[I].xy()*R_0[I].yz()-R_0[I].yy()*R_0[I].xz())/sqrt(D2*D3);  // or=0
                C_1[I].zy() = -(R_0[I].xx()*R_0[I].yz()-R_0[I].xz()*R_0[I].xy())/sqrt(D2*D3); // or=0
                C_1[I].zz() = sqrt(D2/D3);// or=1
            }
        }
        
        //Optimized
        forAll(R_2, I)
        {
            scalar D1 = R_2[I].xx();
            
            if (D1 > 0)
            {
                C_2[I].xx() = 1.0/sqrt(D1);
            }

    
            scalar D2 = R_2[I].xx()*R_2[I].yy() - R_2[I].xy()*R_2[I].xy();
            if (D1 > 0 && D2 > 0)
            {
            	
                C_2[I].yx() = -R_2[I].xy()/sqrt(D1*D2);// or =0
                C_2[I].yy() = sqrt(D1/D2);            // or =1
            }

            scalar D3 = det(R_2[I]);
            if (D2 > 0 && D3 > 0)
            {
                C_2[I].zx() = (R_2[I].xy()*R_2[I].yz()-R_2[I].yy()*R_2[I].xz())/sqrt(D2*D3);  // or=0
                C_2[I].zy() = -(R_2[I].xx()*R_2[I].yz()-R_2[I].xz()*R_2[I].xy())/sqrt(D2*D3); // or=0
                C_2[I].zz() = sqrt(D2/D3);// or=1
            }

        }

        ind_++;
                    
                    
        //Standard
        turbulent1 = C_1&turbulent1;
        turbulent1 = Lund_&turbulent1;
        
        //Optimized
        turbulent2 = C_2&turbulent2;
        turbulent2 = Lund_&turbulent2;
        
        if(turbulent1!=turbulent2)
        {
            
            FatalErrorInFunction
            << "turbulent generated by List<decayingVorton> and decayingVortonList is inconsistent"<< 
            abort(FatalError);
        }
        fixedValueFvPatchField<vector>::operator==(refField_+ turbulent1);
    }
    
    if (Pstream::master())
    {
        //Standard
        for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
        {
	        it().move(this->db().time().deltaT().value());
        }
        
        const auto dt = this->db().time().deltaT().value();
        for(int i=0;i<vortonsList_.currentIdx;i++)
        {
            vortonsList_.location_x_[i] += vortonsList_.velocity_x_[i]*dt;
        }
	
        // Standard, delete the point that out of range
        bool modified;
        do
        {
            modified=false;
            for (SLList<decayingVorton>::iterator it = vortons_.begin(); it!=vortons_.end(); ++it)
            {   
                if (direction_ > 0)
                {
                        //Info<<it().location().x()<<" "<<it().xmax()<<endl;
                    if (it().location().x() > it().xmax())
                    {

                        vortons_.remove(it);
                        modified=true;
                        break;
                    }
                }
                else
                {
                    if (it().location().x() < it().xmax())
                    {
                        vortons_.remove(it);
                        modified=true;
                        break;
                    }
                }
            } 
        } while (modified);
	
        //Optimized
        int write = 0;
        for (int read = 0; read < vortonsList_.currentIdx; ++read)
        {
            const auto p = vortonsList_.location_x_[read];
            const auto xmax = vortonsList_.xmax(read);
            //const auto& p = vortons_[read];


            bool keep;
            if (direction_ > 0)
            {
                keep = (p <= xmax);
            }
            else
            {
                keep = (p >= xmax);  
            }

            if (keep)
            {
                //vortons_[write] = p;
                vortonsList_.length_[write] = vortonsList_.length_[read];
                vortonsList_.location_x_[write] = vortonsList_.location_x_[read];
                vortonsList_.location_y_[write] = vortonsList_.location_y_[read];
                vortonsList_.location_z_[write] = vortonsList_.location_z_[read];
                vortonsList_.omega_x_[write] = vortonsList_.omega_x_[read];
                vortonsList_.omega_y_[write] = vortonsList_.omega_y_[read];
                vortonsList_.omega_z_[write] = vortonsList_.omega_z_[read];
                vortonsList_.velocity_x_[write] = vortonsList_.velocity_x_[read];
                vortonsList_.velocity_y_[write] = vortonsList_.velocity_y_[read];
                vortonsList_.velocity_z_[write] = vortonsList_.velocity_z_[read];
                vortonsList_.xmax_[write] = vortonsList_.xmax_[read];
                write++;
            }
        }

        vortonsList_.currentIdx = write;

        Pout<<"Finishing inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;
    }

auto duration = (std::chrono::duration_cast<std::chrono::microseconds>
                (std::chrono::high_resolution_clock::now()-Start));
Info<<" inflow generator doUpdate time = "<<duration.count()<<endl;     
}

void Foam::decayingTurbulenceFvPatchVectorField::doFastUpdate()
{

        auto Start = std::chrono::high_resolution_clock::now();

        Field<vector>& patchField = *this;
        
        Field<vector> tloc = patch().Cf();
        
        List<List<scalar> > l(Pstream::nProcs());
        List<List<vector> > cf(Pstream::nProcs());
        List<List<vector> > rf(Pstream::nProcs());
        
        l[Pstream::myProcNo()].setSize(LField_.size());
        cf[Pstream::myProcNo()].setSize(tloc.size());
        rf[Pstream::myProcNo()].setSize(refField_.size());
        
        label i = 0;
        forAll(tloc, I)
        {
            l[Pstream::myProcNo()][i]  = LField_[I];
            cf[Pstream::myProcNo()][i] = tloc[I];
            rf[Pstream::myProcNo()][i] = refField_[I];

            ++i;
        }
        
        //Pstream::gatherList(l);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto ldata = l[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),ldata);
            }
            l[src] = ldata;
        }

        //Pstream::gatherList(cf);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto cfdata = cf[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),cfdata);
            }
            cf[src] = cfdata;
        }


        Pstream::gatherList(rf);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto rfdata = rf[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),rfdata);
            }
            rf[src] = rfdata;
        }

        List<scalar> L  = ListListOps::combine<List<scalar> >(l, accessOp<List<scalar> >());
        List<vector> CF = ListListOps::combine<List<vector> >(cf, accessOp<List<vector> >());
        List<vector> RF = ListListOps::combine<List<vector> >(rf, accessOp<List<vector> >());
        
        //List<List<decayingVorton> > v(Pstream::nProcs());

        decayingVortonList  vList;

        if (Pstream::master())
        {
            Pout<<"Starting inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;

            // add for optimized function

                // store the vorton index, which will be compared with
                // the new randomly generated vortion 
                // assume that NUM_VORT=10
                std::vector<int> vortons_idx;
                vortons_idx.reserve(this->vortonsList_.currentIdx);

            forAll(CF, I)
            {

                if (L[I] > 0.0)
                {

                    scalar x    = CF[I].x();
                    scalar ls   = lspot(L[I]);
                    scalar ymin = CF[I].y() - L[I];
                    scalar zmin = CF[I].z() - L[I];

                    // *****************************add for optimized function
                        // This part find the vorton that will be compared with 
                        // the new randomly generated vortion 
                        scalar ymax = CF[I].y() + L[I];
                        scalar zmax = CF[I].z() + L[I];
                        vortons_idx.resize(0);

                        for (int i=0; i<this->vortonsList_.currentIdx;i++)
                        {
                            scalar vortons_y = this->vortonsList_.location_y_[i];
                            scalar vortons_z = this->vortonsList_.location_z_[i];
                            if 
                            (
                                vortons_y<ymax+1*OVERLAP*ls && 
                                vortons_y>ymin-1*OVERLAP*ls && 
                                vortons_z>zmin-1*OVERLAP*ls &&
                                vortons_z<zmax+1*OVERLAP*ls 
                            )
                            {
                                vortons_idx.push_back(i);
                            }
                        }


                    const auto randomy0 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy1 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy2 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy3 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy4 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy5 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy6 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy7 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy8 = ymin+ranGen.scalar01()*2*L[I];
                    const auto randomy9 = ymin+ranGen.scalar01()*2*L[I];


                    const auto randomz0 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz1 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz2 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz3 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz4 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz5 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz6 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz7 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz8 = zmin+ranGen.scalar01()*2*L[I];
                    const auto randomz9 = zmin+ranGen.scalar01()*2*L[I];
                    // **********************************************************


                    // Try 10 vortons, insert the allowed part of vortons

                    //Optimized version, it assumed that NUM_VORT=10
                    List<bool> allowedVector(10,true);
                    List<vector> locationList(0);
                    List<bool> comparison(45);

                    vector location0((direction_ > 0) ? x-ls : x+ls, randomy0, randomz0);
                    vector location1((direction_ > 0) ? x-ls : x+ls, randomy1, randomz1);
                    vector location2((direction_ > 0) ? x-ls : x+ls, randomy2, randomz2); 
                    vector location3((direction_ > 0) ? x-ls : x+ls, randomy3, randomz3); 
                    vector location4((direction_ > 0) ? x-ls : x+ls, randomy4, randomz4);
                    vector location5((direction_ > 0) ? x-ls : x+ls, randomy5, randomz5);
                    vector location6((direction_ > 0) ? x-ls : x+ls, randomy6, randomz6); 
                    vector location7((direction_ > 0) ? x-ls : x+ls, randomy7, randomz7);
                    vector location8((direction_ > 0) ? x-ls : x+ls, randomy8, randomz8);
                    vector location9((direction_ > 0) ? x-ls : x+ls, randomy9, randomz9);
                        locationList.append(location0);
                        locationList.append(location1);
                        locationList.append(location2);
                        locationList.append(location3);
                        locationList.append(location4);
                        locationList.append(location5);
                        locationList.append(location6);
                        locationList.append(location7);
                        locationList.append(location8);
                        locationList.append(location9);
                        const auto OVERLAPls2 = OVERLAP*ls*OVERLAP*ls;
                        /*int k=0;
                        for(int i=0;i<10;i++)
                        {
                            for(int j=0;j<i;j++)
                            {
                                Info<<k<<"-"<<j<<"-"<<i<<endl;
                                comparison[k] = magSqr(locationList[j]-locationList[i])> OVERLAPls2;
                                k++;
                            }
                        }*/
                        //List<bool> comparison2(45);
                        {
                            comparison[0 ] = magSqr(locationList[0]-locationList[1])> OVERLAPls2;

                            comparison[1 ] = magSqr(locationList[0]-locationList[2])> OVERLAPls2;
                            comparison[2 ] = magSqr(locationList[1]-locationList[2])> OVERLAPls2;

                            comparison[3 ] = magSqr(locationList[0]-locationList[3])> OVERLAPls2;
                            comparison[4 ] = magSqr(locationList[1]-locationList[3])> OVERLAPls2;
                            comparison[5 ] = magSqr(locationList[2]-locationList[3])> OVERLAPls2;

                            comparison[6 ] = magSqr(locationList[0]-locationList[4])> OVERLAPls2;
                            comparison[7 ] = magSqr(locationList[1]-locationList[4])> OVERLAPls2;
                            comparison[8 ] = magSqr(locationList[2]-locationList[4])> OVERLAPls2;
                            comparison[9 ] = magSqr(locationList[3]-locationList[4])> OVERLAPls2;

                            comparison[10] = magSqr(locationList[0]-locationList[5])> OVERLAPls2;
                            comparison[11] = magSqr(locationList[1]-locationList[5])> OVERLAPls2;
                            comparison[12] = magSqr(locationList[2]-locationList[5])> OVERLAPls2;
                            comparison[13] = magSqr(locationList[3]-locationList[5])> OVERLAPls2;
                            comparison[14] = magSqr(locationList[4]-locationList[5])> OVERLAPls2;

                            comparison[15] = magSqr(locationList[0]-locationList[6])> OVERLAPls2;
                            comparison[16] = magSqr(locationList[1]-locationList[6])> OVERLAPls2;
                            comparison[17] = magSqr(locationList[2]-locationList[6])> OVERLAPls2;
                            comparison[18] = magSqr(locationList[3]-locationList[6])> OVERLAPls2;
                            comparison[19] = magSqr(locationList[4]-locationList[6])> OVERLAPls2;
                            comparison[20] = magSqr(locationList[5]-locationList[6])> OVERLAPls2;

                            comparison[21] = magSqr(locationList[0]-locationList[7])> OVERLAPls2;
                            comparison[22] = magSqr(locationList[1]-locationList[7])> OVERLAPls2;
                            comparison[23] = magSqr(locationList[2]-locationList[7])> OVERLAPls2;
                            comparison[24] = magSqr(locationList[3]-locationList[7])> OVERLAPls2;
                            comparison[25] = magSqr(locationList[4]-locationList[7])> OVERLAPls2;
                            comparison[26] = magSqr(locationList[5]-locationList[7])> OVERLAPls2;
                            comparison[27] = magSqr(locationList[6]-locationList[7])> OVERLAPls2;

                            comparison[28] = magSqr(locationList[0]-locationList[8])> OVERLAPls2;
                            comparison[29] = magSqr(locationList[1]-locationList[8])> OVERLAPls2;
                            comparison[30] = magSqr(locationList[2]-locationList[8])> OVERLAPls2;
                            comparison[31] = magSqr(locationList[3]-locationList[8])> OVERLAPls2;
                            comparison[32] = magSqr(locationList[4]-locationList[8])> OVERLAPls2;
                            comparison[33] = magSqr(locationList[5]-locationList[8])> OVERLAPls2;
                            comparison[34] = magSqr(locationList[6]-locationList[8])> OVERLAPls2;
                            comparison[35] = magSqr(locationList[7]-locationList[8])> OVERLAPls2;

                            comparison[36] = magSqr(locationList[0]-locationList[9])> OVERLAPls2;
                            comparison[37] = magSqr(locationList[1]-locationList[9])> OVERLAPls2;
                            comparison[38] = magSqr(locationList[2]-locationList[9])> OVERLAPls2;
                            comparison[39] = magSqr(locationList[3]-locationList[9])> OVERLAPls2;
                            comparison[40] = magSqr(locationList[4]-locationList[9])> OVERLAPls2;
                            comparison[41] = magSqr(locationList[5]-locationList[9])> OVERLAPls2;
                            comparison[42] = magSqr(locationList[6]-locationList[9])> OVERLAPls2;
                            comparison[43] = magSqr(locationList[7]-locationList[9])> OVERLAPls2;
                            comparison[44] = magSqr(locationList[8]-locationList[9])> OVERLAPls2;
                        }
                        //Info<<comparison<<endl;
                        //Info<<comparison2<<endl;
                        //std::exit(0);
                        //compared with existing vortons
                        for (int i = 0; i<vortons_idx.size(); i++)
                        {
                            const label idx = vortons_idx[i];
                            const scalar vortx = this->vortonsList_.location_x_[idx];
                            const scalar vorty = this->vortonsList_.location_y_[idx];
                            const scalar vortz = this->vortonsList_.location_z_[idx];
                            const vector vort(vortx,vorty,vortz);

                            double d0 = mag(locationList[0] - vort);
                            double d1 = mag(locationList[1] - vort);
                            double d2 = mag(locationList[2] - vort);
                            double d3 = mag(locationList[3] - vort);
                            double d4 = mag(locationList[4] - vort);
                            double d5 = mag(locationList[5] - vort);
                            double d6 = mag(locationList[6] - vort);
                            double d7 = mag(locationList[7] - vort);
                            double d8 = mag(locationList[8] - vort);
                            double d9 = mag(locationList[9] - vort);


                            allowedVector[0]=(d0 >= OVERLAP*ls)&&allowedVector[0];
                            allowedVector[1]=(d1 >= OVERLAP*ls)&&allowedVector[1];
                            allowedVector[2]=(d2 >= OVERLAP*ls)&&allowedVector[2];
                            allowedVector[3]=(d3 >= OVERLAP*ls)&&allowedVector[3];
                            allowedVector[4]=(d4 >= OVERLAP*ls)&&allowedVector[4];
                            allowedVector[5]=(d5 >= OVERLAP*ls)&&allowedVector[5];
                            allowedVector[6]=(d6 >= OVERLAP*ls)&&allowedVector[6];
                            allowedVector[7]=(d7 >= OVERLAP*ls)&&allowedVector[7];
                            allowedVector[8]=(d8 >= OVERLAP*ls)&&allowedVector[8];
                            allowedVector[9]=(d9 >= OVERLAP*ls)&&allowedVector[9];
                            int stillLoop = 
                            allowedVector[1]+
                            allowedVector[2]+
                            allowedVector[3]+
                            allowedVector[4]+
                            allowedVector[5]+
                            allowedVector[6]+
                            allowedVector[7]+
                            allowedVector[8]+
                            allowedVector[9]+
                            allowedVector[0];

                            if(stillLoop==0)
                            {
                                break;
                            }
                        }

                        // compared with randomly generated vortons
                        /*int K =0;
                        for(int i=0;i<10;i++)
                        {
                            bool allowed = allowedVector[i];
                            for(int j=0;j<i;j++)
                            {
                                const bool al = comparison[K]||(allowedVector[j]==false);
                                allowed = allowed&&al;
                                allowedVector[i] = allowed;
                                K++;
                            }
                        }*/
                        {   //k=0 j=0 i=1
                            {
                                bool allowed = allowedVector[1];
                                const bool al = comparison[0]||(allowedVector[0]==false);
                                allowed = allowed&&al;
                                allowedVector[1] = allowed;
                            }
                            //k=1 2, j=0 1, i=2
                            {
                                bool allowed = allowedVector[2];
                                const bool al0 = comparison[1]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[2]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                allowedVector[2] = allowed;
                            }
                            //k=3 4 5 , j=0 1 2, i=3
                            {
                                bool allowed = allowedVector[3];
                                const bool al0 = comparison[3]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[4]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[5]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                allowedVector[3] = allowed;
                            }

                            //k=6 7 8 9 , j=0 1 2 3, i=4
                            {
                                bool allowed = allowedVector[4];
                                const bool al0 = comparison[6]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[7]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[8]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[9]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                allowedVector[4] = allowed;
                            }

                            //k=10 11 12 13 14 , j=0 1 2 3 4, i=5
                            {
                                bool allowed = allowedVector[5];
                                const bool al0 = comparison[10]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[11]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[12]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[13]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[14]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                allowedVector[5] = allowed;
                            }

                            //k=15 16 17 18 19 20 , j=0 1 2 3 4 5, i=6
                            {
                                bool allowed = allowedVector[6];
                                const bool al0 = comparison[15]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[16]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[17]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[18]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[19]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[20]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                allowedVector[6] = allowed;
                            }

                            //k=21 22 23 24 25 26 27 , j=0 1 2 3 4 5 6, i=7
                            {
                                bool allowed = allowedVector[7];
                                const bool al0 = comparison[21]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[22]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[23]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[24]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[25]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[26]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[27]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                allowedVector[7] = allowed;
                            }

                            //k=28 29 30 31 32 33 34 35 , j=0 1 2 3 4 5 6 7, i=8
                            {
                                bool allowed = allowedVector[8];
                                const bool al0 = comparison[28]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[29]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[30]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[31]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[32]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[33]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[34]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                const bool al7 = comparison[35]||(allowedVector[7]==false);
                                allowed = allowed&&al7;
                                allowedVector[8] = allowed;
                            }

                            //k=36 37 38 39 40 41 42 43 44, j=0 1 2 3 4 5 6 7 8, i=9
                            {
                                bool allowed = allowedVector[9];
                                const bool al0 = comparison[36]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[37]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[38]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[39]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[40]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[41]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[42]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                const bool al7 = comparison[43]||(allowedVector[7]==false);
                                allowed = allowed&&al7;
                                const bool al8 = comparison[44]||(allowedVector[8]==false);
                                allowed = allowed&&al8;
                                allowedVector[9] = allowed;
                            }
                        }


                        int j=0;
                        for(int i=0;i<10;i++)
                        {
                            if(allowedVector[i]==true)
                            {
                                vector omg = 2*ranGen.sample01<vector>() - pTraits<vector>::one;
                                omg = omg/mag(omg);

                                const auto omega = omg;
                                vortonsList_.append
                                (
                                    L[I],
                                    locationList[i].x(),
                                    locationList[i].y(),
                                    locationList[i].z(),
                                    omega.x(),
                                    omega.y(),
                                    omega.z(),
                                    RF[I].x(),
                                    RF[I].y(),
                                    RF[I].z(),
                                    (direction_ > 0) ? x+ls : x-ls
                                );
                                j++;
                            //Info<<"vortionsList.insert"<<x<<"-"<<ls<<endl;
                            }
                        }
                }
            }
            Pout<<"The number of vortons is "<<vortonsList_.currentIdx<<endl;
            vList = vortonsList_;
        }


        //Optimized
        //Pstream::scatter(vList);

        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label dest = this->activeProcsNo[i];

            //from master to dest
            if(Pstream::myProcNo()==dest ||Pstream::master() )
            {
                this->p2pSend(Pstream::masterNo(),dest,vList);
            }
        }

        //Optimized
        Foam::decayingVortonList& VList = vList;
        if (size() > 0)
        {
            Field<vector> turbulent2(refField_.size(), pTraits<vector>::zero);
            forAll(patchField, I)
            {
                vector pt = tloc[I];
                const scalar ptx = pt.x();
                const scalar pty = pt.y();
                const scalar ptz = pt.z();

                /*for(int i=0;i<VList.currentIdx;i++)
                {
                    int idx = VList.currentIdx -1-i;
                    if (mag(VList.location(idx) - pt) < lspot(VList.length(idx))) 
                    {
                        turbulent2[I] += VList.velocityAt(pt,idx);
                    }
                }*/
                const int remain = VList.currentIdx%4;
                for(int i=0;i<VList.currentIdx-remain;i=i+4)
                {
                    int idx0 = VList.currentIdx -1-(i+0);
                    int idx1 = VList.currentIdx -1-(i+1);
                    int idx2 = VList.currentIdx -1-(i+2);
                    int idx3 = VList.currentIdx -1-(i+3);
                    bool r0 = mag(VList.location(idx0) - pt) < lspot(VList.length(idx0));
                    bool r1 = mag(VList.location(idx1) - pt) < lspot(VList.length(idx1));
                    bool r2 = mag(VList.location(idx2) - pt) < lspot(VList.length(idx2));
                    bool r3 = mag(VList.location(idx3) - pt) < lspot(VList.length(idx3));

                    if(r0||r1||r2||r3)
                    {
                            vector dv0 = pt - vector(VList.location_x_[idx0],VList.location_y_[idx0],VList.location_z_[idx0]);
                            vector dv1 = pt - vector(VList.location_x_[idx1],VList.location_y_[idx1],VList.location_z_[idx1]);
                            vector dv2 = pt - vector(VList.location_x_[idx2],VList.location_y_[idx2],VList.location_z_[idx2]);
                            vector dv3 = pt - vector(VList.location_x_[idx3],VList.location_y_[idx3],VList.location_z_[idx3]);
                            
                            scalar nrm2_0 = magSqr(dv0);
                            scalar nrm2_1 = magSqr(dv1);
                            scalar nrm2_2 = magSqr(dv2);
                            scalar nrm2_3 = magSqr(dv3);

                            vector t0 = dv0 ^ vector(VList.omega_x_[idx0],VList.omega_y_[idx0],VList.omega_z_[idx0]);
                            vector t1 = dv1 ^ vector(VList.omega_x_[idx1],VList.omega_y_[idx1],VList.omega_z_[idx1]);
                            vector t2 = dv2 ^ vector(VList.omega_x_[idx2],VList.omega_y_[idx2],VList.omega_z_[idx2]);
                            vector t3 = dv3 ^ vector(VList.omega_x_[idx3],VList.omega_y_[idx3],VList.omega_z_[idx3]);

                            //test
                            scalar re0 = -(M_PI/2)*nrm2_0/(VList.length_[idx0]*VList.length_[idx0]);
                            scalar re1 = -(M_PI/2)*nrm2_1/(VList.length_[idx1]*VList.length_[idx1]);
                            scalar re2 = -(M_PI/2)*nrm2_2/(VList.length_[idx2]*VList.length_[idx2]);
                            scalar re3 = -(M_PI/2)*nrm2_3/(VList.length_[idx3]*VList.length_[idx3]);


                            //__m256d result = vec256_expd(_mm256_setr_pd(re0,re1,re2,re3));


                            scalar exp0 = (1/VList.length_[idx0])*exp(-(M_PI/2)*nrm2_0/(VList.length_[idx0]*VList.length_[idx0]));
                            scalar exp1 = (1/VList.length_[idx1])*exp(-(M_PI/2)*nrm2_1/(VList.length_[idx1]*VList.length_[idx1]));
                            scalar exp2 = (1/VList.length_[idx2])*exp(-(M_PI/2)*nrm2_2/(VList.length_[idx2]*VList.length_[idx2]));
                            scalar exp3 = (1/VList.length_[idx3])*exp(-(M_PI/2)*nrm2_3/(VList.length_[idx3]*VList.length_[idx3]));

                            /*scalar exp0fromVec =  _mm256_cvtsd_f64(result);

                            __m128d low = _mm256_castpd256_pd128(result);
                            scalar exp1fromVec =  _mm_cvtsd_f64(_mm_unpackhi_pd(low, low));

                            scalar exp2fromVec = _mm_cvtsd_f64(_mm256_extractf128_pd(result, 1));

                            __m128d high = _mm256_extractf128_pd(result, 1); 
                            scalar exp3fromVec = _mm_cvtsd_f64(_mm_unpackhi_pd(high, high));*/

                            //std::exit(0);
                            vector R0 = exp0*t0;
                            vector R1 = exp1*t1;
                            vector R2 = exp2*t2;
                            vector R3 = exp3*t3;
                            //vector R0 = exp0fromVec*t0*(1/VList.length_[idx0]);
                            //vector R1 = exp1fromVec*t1*(1/VList.length_[idx1]);
                            //vector R2 = exp2fromVec*t2*(1/VList.length_[idx2]);
                            //vector R3 = exp3fromVec*t3*(1/VList.length_[idx3]);
                        if (r0) 
                        {
                            turbulent2[I] += R0;
                        }
                        if (r1) 
                        {
                            turbulent2[I] += R1;
                        }
                        if (r2) 
                        {
                            turbulent2[I] += R2;
                        }
                        if (r3) 
                        {
                            turbulent2[I] += R3;
                        }
                    }

                }
                for(int i=VList.currentIdx-remain;i<VList.currentIdx;i=i+1)
                {
                    int idx = VList.currentIdx -1-i;
                    if (mag(VList.location(idx) - pt) < lspot(VList.length(idx))) 
                    {
                        turbulent2[I] += VList.velocityAt(pt,idx);
                    }
                }
            }



            this->R_2 = ((ind_ - 1.0)/ind_)*this->R_2 + (1.0/ind_)*sqr(turbulent2);
            Field<tensor> C_2(R_2.size(), pTraits<tensor>::zero);
            
            //Optimized
            forAll(C_2, I)
            {
                C_2[I].xx() = 1.0;
                C_2[I].yy() = 1.0;
                C_2[I].zz() = 1.0;
            }
        
            
            //Optimized
            forAll(R_2, I)
            {
                scalar D1 = R_2[I].xx();
                
                if (D1 > 0)
                {
                    C_2[I].xx() = 1.0/sqrt(D1);
                }

        
                scalar D2 = R_2[I].xx()*R_2[I].yy() - R_2[I].xy()*R_2[I].xy();
                if (D1 > 0 && D2 > 0)
                {
                    
                    C_2[I].yx() = -R_2[I].xy()/sqrt(D1*D2);// or =0
                    C_2[I].yy() = sqrt(D1/D2);            // or =1
                }

                scalar D3 = det(R_2[I]);
                if (D2 > 0 && D3 > 0)
                {
                    C_2[I].zx() = (R_2[I].xy()*R_2[I].yz()-R_2[I].yy()*R_2[I].xz())/sqrt(D2*D3);  // or=0
                    C_2[I].zy() = -(R_2[I].xx()*R_2[I].yz()-R_2[I].xz()*R_2[I].xy())/sqrt(D2*D3); // or=0
                    C_2[I].zz() = sqrt(D2/D3);// or=1
                }

            }

            ind_++;
            //Optimized
            turbulent2 = C_2&turbulent2;

            turbulent2 = Lund_&turbulent2;

            fixedValueFvPatchField<vector>::operator==(refField_+ turbulent2);

        }

        if (Pstream::master())
        {

            const auto dt = this->db().time().deltaT().value();
            for(int i=0;i<vortonsList_.currentIdx;i++)
            {
                vortonsList_.location_x_[i] += vortonsList_.velocity_x_[i]*dt;
            }
        
            //Optimized
            int write = 0;
            for (int read = 0; read < vortonsList_.currentIdx; ++read)
            {
                const auto p = vortonsList_.location_x_[read];
                const auto xmax = vortonsList_.xmax(read);
                //const auto& p = vortons_[read];


                bool keep;
                if (direction_ > 0)
                {
                    keep = (p <= xmax);
                }
                else
                {
                    keep = (p >= xmax);  
                }

                if (keep)
                {
                    //vortons_[write] = p;
                    vortonsList_.length_[write] = vortonsList_.length_[read];
                    vortonsList_.location_x_[write] = vortonsList_.location_x_[read];
                    vortonsList_.location_y_[write] = vortonsList_.location_y_[read];
                    vortonsList_.location_z_[write] = vortonsList_.location_z_[read];
                    vortonsList_.omega_x_[write] = vortonsList_.omega_x_[read];
                    vortonsList_.omega_y_[write] = vortonsList_.omega_y_[read];
                    vortonsList_.omega_z_[write] = vortonsList_.omega_z_[read];
                    vortonsList_.velocity_x_[write] = vortonsList_.velocity_x_[read];
                    vortonsList_.velocity_y_[write] = vortonsList_.velocity_y_[read];
                    vortonsList_.velocity_z_[write] = vortonsList_.velocity_z_[read];
                    vortonsList_.xmax_[write] = vortonsList_.xmax_[read];
                    write++;
                }
            }

            vortonsList_.currentIdx = write;
            Pout<<"Finishing inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;


        }
        auto duration = (std::chrono::duration_cast<std::chrono::microseconds>
                        (std::chrono::high_resolution_clock::now()-Start));
        Info<<" inflow generator doUpdate time = "<<duration.count()<<endl;   
}

void Foam::decayingTurbulenceFvPatchVectorField::doOriginalUpdate()
{
auto Start = std::chrono::high_resolution_clock::now();
    Field<vector>& patchField = *this;
    
    Field<vector> tloc = patch().Cf();
    
    List<List<scalar> > l(Pstream::nProcs());
    List<List<vector> > cf(Pstream::nProcs());
    List<List<vector> > rf(Pstream::nProcs());
    
    l[Pstream::myProcNo()].setSize(LField_.size());
    cf[Pstream::myProcNo()].setSize(tloc.size());
    rf[Pstream::myProcNo()].setSize(refField_.size());
    
    label i = 0;
    forAll(tloc, I)
    {
        l[Pstream::myProcNo()][i]  = LField_[I];
        cf[Pstream::myProcNo()][i] = tloc[I];
        rf[Pstream::myProcNo()][i] = refField_[I];

        ++i;
    }
    
    Pstream::gatherList(l);
    Pstream::gatherList(cf);
    Pstream::gatherList(rf);
    
    List<scalar> L  = ListListOps::combine<List<scalar> >(l, accessOp<List<scalar> >());
    List<vector> CF = ListListOps::combine<List<vector> >(cf, accessOp<List<vector> >());
    List<vector> RF = ListListOps::combine<List<vector> >(rf, accessOp<List<vector> >());
    
    List<List<decayingVorton> > v(Pstream::nProcs());
    
    if (Pstream::master())
    {
        Pout<<"Starting inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;
        forAll(CF, I)
        {
            if (L[I] > 0.0)
            {
                scalar x    = CF[I].x();
                scalar ls   = lspot(L[I]);
                scalar ymin = CF[I].y() - L[I];
                scalar zmin = CF[I].z() - L[I];

                for (label k = 0; k < NUM_VORT; k++)
                {
                    vector v((direction_ > 0) ? x-ls : x+ls, ymin+ranGen.scalar01()*2*L[I], zmin+ranGen.scalar01()*2*L[I]);
                    bool allowed = true;
                    for (SLList<decayingVorton>::const_iterator it = vortons_.begin(); it != vortons_.end(); ++it)
                    {
                        if (mag(v - it().location()) < OVERLAP*ls)
                        {
                            allowed = false;
                            break;
                        }
                    }
                    if (!allowed)
                        continue;
                    else
                    {
                        vortons_.insert(decayingVorton(L[I], v, RF[I], (direction_ > 0) ? x+ls : x-ls));
                        if(debug)
                        {
                            nVortField_[I]++;
                        }
                    }
                }
            }
        }

        Pout<<"The number of vortons is "<<vortons_.size()<<endl;

        v[Pstream::myProcNo()].setSize(vortons_.size());
        i = 0;
        for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
            v[Pstream::myProcNo()][i++] = it();
    }
    
    Pstream::scatterList(v);
    
    List<decayingVorton> V = ListListOps::combine<List<decayingVorton> >(v, accessOp<List<decayingVorton> >());
    
    if (size() > 0)
    {
        Field<vector> turbulent(refField_.size(), pTraits<vector>::zero);
        
        forAll(patchField, I)
        {
            vector pt = tloc[I];
            
            forAll(V, vI)
            {
                const decayingVorton& vorton = V[vI];

                if (mag(vorton.location() - pt) < lspot(vorton.length())) 
                    turbulent[I] += vorton.velocityAt(pt);
            }
        }
//Field<symmTensor> R_0;
         R_0 = ((ind_ - 1.0)/ind_)*R_0 + (1.0/ind_)*sqr(turbulent);

        Field<tensor> C_(R_0.size(), pTraits<tensor>::zero);
        forAll(C_, I)
        {
            C_[I].xx() = 1.0;
            C_[I].yy() = 1.0;
            C_[I].zz() = 1.0;
        }

        forAll(R_0, I)
        {
            scalar D1 = R_0[I].xx();
            if (D1 > 0)
                C_[I].xx() = 1.0/sqrt(D1);
    
            scalar D2 = R_0[I].xx()*R_0[I].yy() - R_0[I].xy()*R_0[I].xy();
            if (D1 > 0 && D2 > 0)
            {
                C_[I].yx() = -R_0[I].xy()/sqrt(D1*D2);
                C_[I].yy() = sqrt(D1/D2);
            }

            scalar D3 = det(R_0[I]);
            if (D2 > 0 && D3 > 0)
            {
                C_[I].zx() = (R_0[I].xy()*R_0[I].yz()-R_0[I].yy()*R_0[I].xz())/sqrt(D2*D3);
                C_[I].zy() = -(R_0[I].xx()*R_0[I].yz()-R_0[I].xz()*R_0[I].xy())/sqrt(D2*D3);
                C_[I].zz() = sqrt(D2/D3);
            }
        }

        ind_++;
        
        turbulent = C_&turbulent;
        turbulent = Lund_&turbulent;

        fixedValueFvPatchField<vector>::operator==(refField_+ turbulent);
    }
    
    if (Pstream::master())
    {
        for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
	    it().move(this->db().time().deltaT().value());
	
        bool modified;
        do
        {
            modified=false;
            for (SLList<decayingVorton>::iterator it = vortons_.begin(); it!=vortons_.end(); ++it)
            {   
	        if (direction_ > 0)
		{
                    if (it().location().x() > it().xmax())
                    {
                        vortons_.remove(it);
                        modified=true;
                        break;
                    }
		}
		else
		{
                    if (it().location().x() < it().xmax())
                    {
                        vortons_.remove(it);
                        modified=true;
                        break;
                    }
		}
            } 
        } while (modified);
	
        Pout<<"Finishing inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;
    }
auto duration = (std::chrono::duration_cast<std::chrono::microseconds>
                (std::chrono::high_resolution_clock::now()-Start));
Info<<" inflow generator doUpdate time = "<<duration.count()<<endl;   
}

void Foam::decayingTurbulenceFvPatchVectorField::doComparisonUpdate()
{

    Field<vector>& patchField = *this;

    // For comparison
    Field<vector> TurbulentStd;
    Field<vector> TurbulentOpt;
    List<bool> allowedForStd(0);
    List<bool> allowedForOpt(0);

    List<scalar> randomy(0);
    List<scalar> randomz(0);
    List<vector> omegavector(0);
    label randomy_idx=0;
    label randomz_idx=0;
    label omegavector_idx=0;


    label indStd = ind_;
    label indOpt = ind_;
//****************************Standard Implementation*********************************** */
    {
        auto Start = std::chrono::high_resolution_clock::now();
        Field<vector> tloc = patch().Cf();
        
        List<List<scalar> > l(Pstream::nProcs());
        List<List<vector> > cf(Pstream::nProcs());
        List<List<vector> > rf(Pstream::nProcs());
        
        l[Pstream::myProcNo()].setSize(LField_.size());
        cf[Pstream::myProcNo()].setSize(tloc.size());
        rf[Pstream::myProcNo()].setSize(refField_.size());
        
        label i = 0;
        forAll(tloc, I)
        {
            l[Pstream::myProcNo()][i]  = LField_[I];
            cf[Pstream::myProcNo()][i] = tloc[I];
            rf[Pstream::myProcNo()][i] = refField_[I];

            ++i;
        }
        
        Pstream::gatherList(l);
        Pstream::gatherList(cf);
        Pstream::gatherList(rf);
        
        List<scalar> L  = ListListOps::combine<List<scalar> >(l, accessOp<List<scalar> >());
        List<vector> CF = ListListOps::combine<List<vector> >(cf, accessOp<List<vector> >());
        List<vector> RF = ListListOps::combine<List<vector> >(rf, accessOp<List<vector> >());
        
        List<List<decayingVorton> > v(Pstream::nProcs());
        
        if (Pstream::master())
        {
            Pout<<"Starting inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;
            forAll(CF, I)
            {
                if (L[I] > 0.0)
                {
                    scalar x    = CF[I].x();
                    scalar ls   = lspot(L[I]);
                    scalar ymin = CF[I].y() - L[I];
                    scalar zmin = CF[I].z() - L[I];

                    for (label k = 0; k < NUM_VORT; k++)
                    {

                        //*****Consistent Random Number for comparison****//
                            //- Original Code
                            //vector v((direction_ > 0) ? x-ls : x+ls, ymin+ranGen.scalar01()*2*L[I], zmin+ranGen.scalar01()*2*L[I]);
                        
                            //- New Code
                            const scalar yrangen = ymin+ranGen.scalar01()*2*L[I];
                            const scalar zrangen = zmin+ranGen.scalar01()*2*L[I];
                            randomy.append(yrangen);
                            randomz.append(zrangen);
                            vector v((direction_>0)?x-ls:x+ls, yrangen, zrangen);
                        //************************************************//

                        bool allowed = true;
                        for (SLList<decayingVorton>::const_iterator it = vortons_.begin(); it != vortons_.end(); ++it)
                        {
                            if (mag(v - it().location()) < OVERLAP*ls)
                            {
                                allowed = false;
                                break;
                            }
                        }
                        if (!allowed)
                        {
                            continue;
                        }

                        else
                        {
                            //*****Consistent Random Number for comparison****//
                                //- Original Code
                                //vortons_.insert(decayingVorton(L[I], v,     RF[I], (direction_ > 0) ? x+ls : x-ls));

                                //- New Code
                                vector omg = 2*ranGen.sample01<vector>() - pTraits<vector>::one;
                                omg = omg/mag(omg);
                                omegavector.append(omg) ;
                                vortons_.insert(decayingVorton(L[I],   v,omg, RF[I], (direction_ > 0) ? x+ls : x-ls));
                            //************************************************//
                            if(debug)
                            {
                                nVortField_[I]++;
                            }
                        }
                    }
                }
            }

            Pout<<"The number of vortons is "<<vortons_.size()<<endl;

            v[Pstream::myProcNo()].setSize(vortons_.size());
            i = 0;
            for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
                v[Pstream::myProcNo()][i++] = it();
        }
        
        Pstream::scatterList(v);
        
        List<decayingVorton> V = ListListOps::combine<List<decayingVorton> >(v, accessOp<List<decayingVorton> >());
        
        if (size() > 0)
        {
            Field<vector> turbulent(refField_.size(), pTraits<vector>::zero);
            
            forAll(patchField, I)
            {
                vector pt = tloc[I];
                
                forAll(V, vI)
                {
                    const decayingVorton& vorton = V[vI];

                    if (mag(vorton.location() - pt) < lspot(vorton.length())) 
                        turbulent[I] += vorton.velocityAt(pt);
                }
            }

            this->R_0 = ((indStd - 1.0)/indStd)*this->R_0 + (1.0/indStd)*sqr(turbulent);

            Field<tensor> C_(R_0.size(), pTraits<tensor>::zero);
            forAll(C_, I)
            {
                C_[I].xx() = 1.0;
                C_[I].yy() = 1.0;
                C_[I].zz() = 1.0;
            }

            forAll(R_0, I)
            {
                scalar D1 = R_0[I].xx();
                if (D1 > 0)
                    C_[I].xx() = 1.0/sqrt(D1);
        
                scalar D2 = R_0[I].xx()*R_0[I].yy() - R_0[I].xy()*R_0[I].xy();
                if (D1 > 0 && D2 > 0)
                {
                    C_[I].yx() = -R_0[I].xy()/sqrt(D1*D2);
                    C_[I].yy() = sqrt(D1/D2);
                }

                scalar D3 = det(R_0[I]);
                if (D2 > 0 && D3 > 0)
                {
                    C_[I].zx() = (R_0[I].xy()*R_0[I].yz()-R_0[I].yy()*R_0[I].xz())/sqrt(D2*D3);
                    C_[I].zy() = -(R_0[I].xx()*R_0[I].yz()-R_0[I].xz()*R_0[I].xy())/sqrt(D2*D3);
                    C_[I].zz() = sqrt(D2/D3);
                }
            }

            indStd++;
            
            turbulent = C_&turbulent;

            turbulent = Lund_&turbulent;

            fixedValueFvPatchField<vector>::operator==(refField_+ turbulent);
            TurbulentStd = turbulent;
        }
        
        if (Pstream::master())
        {
            for (SLList<decayingVorton>::iterator it = vortons_.begin(); it != vortons_.end(); ++it)
            it().move(this->db().time().deltaT().value());
        
            bool modified;
            do
            {
                modified=false;
                for (SLList<decayingVorton>::iterator it = vortons_.begin(); it!=vortons_.end(); ++it)
                {   
                if (direction_ > 0)
                {
                        if (it().location().x() > it().xmax())
                        {
                            vortons_.remove(it);
                            modified=true;
                            break;
                        }
                }
                else
                {
                        if (it().location().x() < it().xmax())
                        {
                            vortons_.remove(it);
                            modified=true;
                            break;
                        }
                }
                } 
            } while (modified);
        
            Pout<<"Finishing inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;
        }
        auto duration = (std::chrono::duration_cast<std::chrono::microseconds>
                    (std::chrono::high_resolution_clock::now()-Start));
        Info<<" inflow generator doUpdate time = "<<duration.count()<<endl;   
    }

//****************************Optimized Implementation*********************************** */
    {
        auto Start = std::chrono::high_resolution_clock::now();

        Field<vector>& patchField = *this;
        
        Field<vector> tloc = patch().Cf();
        
        List<List<scalar> > l(Pstream::nProcs());
        List<List<vector> > cf(Pstream::nProcs());
        List<List<vector> > rf(Pstream::nProcs());
        
        l[Pstream::myProcNo()].setSize(LField_.size());
        cf[Pstream::myProcNo()].setSize(tloc.size());
        rf[Pstream::myProcNo()].setSize(refField_.size());
        
        label i = 0;
        forAll(tloc, I)
        {
            l[Pstream::myProcNo()][i]  = LField_[I];
            cf[Pstream::myProcNo()][i] = tloc[I];
            rf[Pstream::myProcNo()][i] = refField_[I];

            ++i;
        }
        
        //Pstream::gatherList(l);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto ldata = l[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),ldata);
            }
            l[src] = ldata;
        }

        //Pstream::gatherList(cf);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto cfdata = cf[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),cfdata);
            }
            cf[src] = cfdata;
        }


        Pstream::gatherList(rf);
        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label src = this->activeProcsNo[i];
            auto rfdata = rf[src];
            //for "master" rank,    l[src] is empty, 
            //for "src" rank,       l[src] isn't empty.

            //from src to master
            if(Pstream::myProcNo()==src ||Pstream::master() )
            {
                this->p2pSend(src,Pstream::masterNo(),rfdata);
            }
            rf[src] = rfdata;
        }

        List<scalar> L  = ListListOps::combine<List<scalar> >(l, accessOp<List<scalar> >());
        List<vector> CF = ListListOps::combine<List<vector> >(cf, accessOp<List<vector> >());
        List<vector> RF = ListListOps::combine<List<vector> >(rf, accessOp<List<vector> >());
        
        //List<List<decayingVorton> > v(Pstream::nProcs());

        decayingVortonList  vList;

        if (Pstream::master())
        {
            Pout<<"Starting inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;

            // add for optimized function

                // store the vorton index, which will be compared with
                // the new randomly generated vortion 
                // assume that NUM_VORT=10
                std::vector<int> vortons_idx;
                vortons_idx.reserve(this->vortonsList_.currentIdx);

            forAll(CF, I)
            {

                if (L[I] > 0.0)
                {

                    scalar x    = CF[I].x();
                    scalar ls   = lspot(L[I]);
                    scalar ymin = CF[I].y() - L[I];
                    scalar zmin = CF[I].z() - L[I];

                    // *****************************add for optimized function
                        // This part find the vorton that will be compared with 
                        // the new randomly generated vortion 
                        scalar ymax = CF[I].y() + L[I];
                        scalar zmax = CF[I].z() + L[I];
                        vortons_idx.resize(0);

                        for (int i=0; i<this->vortonsList_.currentIdx;i++)
                        {
                            scalar vortons_y = this->vortonsList_.location_y_[i];
                            scalar vortons_z = this->vortonsList_.location_z_[i];
                            if 
                            (
                                vortons_y<ymax+1*OVERLAP*ls && 
                                vortons_y>ymin-1*OVERLAP*ls && 
                                vortons_z>zmin-1*OVERLAP*ls &&
                                vortons_z<zmax+1*OVERLAP*ls 
                            )
                            {
                                vortons_idx.push_back(i);
                            }
                        }

                    const auto randomy0 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy1 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy2 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy3 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy4 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy5 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy6 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy7 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy8 = randomy[randomy_idx];randomy_idx++;
                    const auto randomy9 = randomy[randomy_idx];randomy_idx++;


                    const auto randomz0 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz1 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz2 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz3 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz4 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz5 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz6 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz7 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz8 = randomz[randomz_idx];randomz_idx++;
                    const auto randomz9 = randomz[randomz_idx];randomz_idx++;
                    // **********************************************************


                    // Try 10 vortons, insert the allowed part of vortons

                    //Optimized version, it assumed that NUM_VORT=10
                    List<bool> allowedVector(10,true);
                    List<vector> locationList(0);
                    List<bool> comparison(45);

                    vector location0((direction_ > 0) ? x-ls : x+ls, randomy0, randomz0);
                    vector location1((direction_ > 0) ? x-ls : x+ls, randomy1, randomz1);
                    vector location2((direction_ > 0) ? x-ls : x+ls, randomy2, randomz2); 
                    vector location3((direction_ > 0) ? x-ls : x+ls, randomy3, randomz3); 
                    vector location4((direction_ > 0) ? x-ls : x+ls, randomy4, randomz4);
                    vector location5((direction_ > 0) ? x-ls : x+ls, randomy5, randomz5);
                    vector location6((direction_ > 0) ? x-ls : x+ls, randomy6, randomz6); 
                    vector location7((direction_ > 0) ? x-ls : x+ls, randomy7, randomz7);
                    vector location8((direction_ > 0) ? x-ls : x+ls, randomy8, randomz8);
                    vector location9((direction_ > 0) ? x-ls : x+ls, randomy9, randomz9);
                        locationList.append(location0);
                        locationList.append(location1);
                        locationList.append(location2);
                        locationList.append(location3);
                        locationList.append(location4);
                        locationList.append(location5);
                        locationList.append(location6);
                        locationList.append(location7);
                        locationList.append(location8);
                        locationList.append(location9);
                        const auto OVERLAPls2 = OVERLAP*ls*OVERLAP*ls;
                        /*int k=0;
                        for(int i=0;i<10;i++)
                        {
                            for(int j=0;j<i;j++)
                            {
                                Info<<k<<"-"<<j<<"-"<<i<<endl;
                                comparison[k] = magSqr(locationList[j]-locationList[i])> OVERLAPls2;
                                k++;
                            }
                        }*/
                        //List<bool> comparison2(45);
                        {
                            comparison[0 ] = magSqr(locationList[0]-locationList[1])> OVERLAPls2;

                            comparison[1 ] = magSqr(locationList[0]-locationList[2])> OVERLAPls2;
                            comparison[2 ] = magSqr(locationList[1]-locationList[2])> OVERLAPls2;

                            comparison[3 ] = magSqr(locationList[0]-locationList[3])> OVERLAPls2;
                            comparison[4 ] = magSqr(locationList[1]-locationList[3])> OVERLAPls2;
                            comparison[5 ] = magSqr(locationList[2]-locationList[3])> OVERLAPls2;

                            comparison[6 ] = magSqr(locationList[0]-locationList[4])> OVERLAPls2;
                            comparison[7 ] = magSqr(locationList[1]-locationList[4])> OVERLAPls2;
                            comparison[8 ] = magSqr(locationList[2]-locationList[4])> OVERLAPls2;
                            comparison[9 ] = magSqr(locationList[3]-locationList[4])> OVERLAPls2;

                            comparison[10] = magSqr(locationList[0]-locationList[5])> OVERLAPls2;
                            comparison[11] = magSqr(locationList[1]-locationList[5])> OVERLAPls2;
                            comparison[12] = magSqr(locationList[2]-locationList[5])> OVERLAPls2;
                            comparison[13] = magSqr(locationList[3]-locationList[5])> OVERLAPls2;
                            comparison[14] = magSqr(locationList[4]-locationList[5])> OVERLAPls2;

                            comparison[15] = magSqr(locationList[0]-locationList[6])> OVERLAPls2;
                            comparison[16] = magSqr(locationList[1]-locationList[6])> OVERLAPls2;
                            comparison[17] = magSqr(locationList[2]-locationList[6])> OVERLAPls2;
                            comparison[18] = magSqr(locationList[3]-locationList[6])> OVERLAPls2;
                            comparison[19] = magSqr(locationList[4]-locationList[6])> OVERLAPls2;
                            comparison[20] = magSqr(locationList[5]-locationList[6])> OVERLAPls2;

                            comparison[21] = magSqr(locationList[0]-locationList[7])> OVERLAPls2;
                            comparison[22] = magSqr(locationList[1]-locationList[7])> OVERLAPls2;
                            comparison[23] = magSqr(locationList[2]-locationList[7])> OVERLAPls2;
                            comparison[24] = magSqr(locationList[3]-locationList[7])> OVERLAPls2;
                            comparison[25] = magSqr(locationList[4]-locationList[7])> OVERLAPls2;
                            comparison[26] = magSqr(locationList[5]-locationList[7])> OVERLAPls2;
                            comparison[27] = magSqr(locationList[6]-locationList[7])> OVERLAPls2;

                            comparison[28] = magSqr(locationList[0]-locationList[8])> OVERLAPls2;
                            comparison[29] = magSqr(locationList[1]-locationList[8])> OVERLAPls2;
                            comparison[30] = magSqr(locationList[2]-locationList[8])> OVERLAPls2;
                            comparison[31] = magSqr(locationList[3]-locationList[8])> OVERLAPls2;
                            comparison[32] = magSqr(locationList[4]-locationList[8])> OVERLAPls2;
                            comparison[33] = magSqr(locationList[5]-locationList[8])> OVERLAPls2;
                            comparison[34] = magSqr(locationList[6]-locationList[8])> OVERLAPls2;
                            comparison[35] = magSqr(locationList[7]-locationList[8])> OVERLAPls2;

                            comparison[36] = magSqr(locationList[0]-locationList[9])> OVERLAPls2;
                            comparison[37] = magSqr(locationList[1]-locationList[9])> OVERLAPls2;
                            comparison[38] = magSqr(locationList[2]-locationList[9])> OVERLAPls2;
                            comparison[39] = magSqr(locationList[3]-locationList[9])> OVERLAPls2;
                            comparison[40] = magSqr(locationList[4]-locationList[9])> OVERLAPls2;
                            comparison[41] = magSqr(locationList[5]-locationList[9])> OVERLAPls2;
                            comparison[42] = magSqr(locationList[6]-locationList[9])> OVERLAPls2;
                            comparison[43] = magSqr(locationList[7]-locationList[9])> OVERLAPls2;
                            comparison[44] = magSqr(locationList[8]-locationList[9])> OVERLAPls2;
                        }
                        //Info<<comparison<<endl;
                        //Info<<comparison2<<endl;
                        //std::exit(0);
                        //compared with existing vortons
                        for (int i = 0; i<vortons_idx.size(); i++)
                        {
                            const label idx = vortons_idx[i];
                            const scalar vortx = this->vortonsList_.location_x_[idx];
                            const scalar vorty = this->vortonsList_.location_y_[idx];
                            const scalar vortz = this->vortonsList_.location_z_[idx];
                            const vector vort(vortx,vorty,vortz);

                            double d0 = mag(locationList[0] - vort);
                            double d1 = mag(locationList[1] - vort);
                            double d2 = mag(locationList[2] - vort);
                            double d3 = mag(locationList[3] - vort);
                            double d4 = mag(locationList[4] - vort);
                            double d5 = mag(locationList[5] - vort);
                            double d6 = mag(locationList[6] - vort);
                            double d7 = mag(locationList[7] - vort);
                            double d8 = mag(locationList[8] - vort);
                            double d9 = mag(locationList[9] - vort);


                            allowedVector[0]=(d0 >= OVERLAP*ls)&&allowedVector[0];
                            allowedVector[1]=(d1 >= OVERLAP*ls)&&allowedVector[1];
                            allowedVector[2]=(d2 >= OVERLAP*ls)&&allowedVector[2];
                            allowedVector[3]=(d3 >= OVERLAP*ls)&&allowedVector[3];
                            allowedVector[4]=(d4 >= OVERLAP*ls)&&allowedVector[4];
                            allowedVector[5]=(d5 >= OVERLAP*ls)&&allowedVector[5];
                            allowedVector[6]=(d6 >= OVERLAP*ls)&&allowedVector[6];
                            allowedVector[7]=(d7 >= OVERLAP*ls)&&allowedVector[7];
                            allowedVector[8]=(d8 >= OVERLAP*ls)&&allowedVector[8];
                            allowedVector[9]=(d9 >= OVERLAP*ls)&&allowedVector[9];
                            int stillLoop = 
                            allowedVector[1]+
                            allowedVector[2]+
                            allowedVector[3]+
                            allowedVector[4]+
                            allowedVector[5]+
                            allowedVector[6]+
                            allowedVector[7]+
                            allowedVector[8]+
                            allowedVector[9]+
                            allowedVector[0];

                            if(stillLoop==0)
                            {
                                break;
                            }
                        }

                        // compared with randomly generated vortons
                        /*int K =0;
                        for(int i=0;i<10;i++)
                        {
                            bool allowed = allowedVector[i];
                            for(int j=0;j<i;j++)
                            {
                                const bool al = comparison[K]||(allowedVector[j]==false);
                                allowed = allowed&&al;
                                allowedVector[i] = allowed;
                                K++;
                            }
                        }*/
                        {   //k=0 j=0 i=1
                            {
                                bool allowed = allowedVector[1];
                                const bool al = comparison[0]||(allowedVector[0]==false);
                                allowed = allowed&&al;
                                allowedVector[1] = allowed;
                            }
                            //k=1 2, j=0 1, i=2
                            {
                                bool allowed = allowedVector[2];
                                const bool al0 = comparison[1]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[2]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                allowedVector[2] = allowed;
                            }
                            //k=3 4 5 , j=0 1 2, i=3
                            {
                                bool allowed = allowedVector[3];
                                const bool al0 = comparison[3]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[4]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[5]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                allowedVector[3] = allowed;
                            }

                            //k=6 7 8 9 , j=0 1 2 3, i=4
                            {
                                bool allowed = allowedVector[4];
                                const bool al0 = comparison[6]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[7]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[8]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[9]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                allowedVector[4] = allowed;
                            }

                            //k=10 11 12 13 14 , j=0 1 2 3 4, i=5
                            {
                                bool allowed = allowedVector[5];
                                const bool al0 = comparison[10]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[11]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[12]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[13]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[14]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                allowedVector[5] = allowed;
                            }

                            //k=15 16 17 18 19 20 , j=0 1 2 3 4 5, i=6
                            {
                                bool allowed = allowedVector[6];
                                const bool al0 = comparison[15]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[16]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[17]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[18]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[19]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[20]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                allowedVector[6] = allowed;
                            }

                            //k=21 22 23 24 25 26 27 , j=0 1 2 3 4 5 6, i=7
                            {
                                bool allowed = allowedVector[7];
                                const bool al0 = comparison[21]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[22]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[23]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[24]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[25]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[26]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[27]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                allowedVector[7] = allowed;
                            }

                            //k=28 29 30 31 32 33 34 35 , j=0 1 2 3 4 5 6 7, i=8
                            {
                                bool allowed = allowedVector[8];
                                const bool al0 = comparison[28]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[29]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[30]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[31]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[32]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[33]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[34]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                const bool al7 = comparison[35]||(allowedVector[7]==false);
                                allowed = allowed&&al7;
                                allowedVector[8] = allowed;
                            }

                            //k=36 37 38 39 40 41 42 43 44, j=0 1 2 3 4 5 6 7 8, i=9
                            {
                                bool allowed = allowedVector[9];
                                const bool al0 = comparison[36]||(allowedVector[0]==false);
                                allowed = allowed&&al0;
                                const bool al1 = comparison[37]||(allowedVector[1]==false);
                                allowed = allowed&&al1;
                                const bool al2 = comparison[38]||(allowedVector[2]==false);
                                allowed = allowed&&al2;
                                const bool al3 = comparison[39]||(allowedVector[3]==false);
                                allowed = allowed&&al3;
                                const bool al4 = comparison[40]||(allowedVector[4]==false);
                                allowed = allowed&&al4;
                                const bool al5 = comparison[41]||(allowedVector[5]==false);
                                allowed = allowed&&al5;
                                const bool al6 = comparison[42]||(allowedVector[6]==false);
                                allowed = allowed&&al6;
                                const bool al7 = comparison[43]||(allowedVector[7]==false);
                                allowed = allowed&&al7;
                                const bool al8 = comparison[44]||(allowedVector[8]==false);
                                allowed = allowed&&al8;
                                allowedVector[9] = allowed;
                            }
                        }


                        int j=0;
                        for(int i=0;i<10;i++)
                        {
                            allowedForOpt.append(allowedVector[i]);
                            if(allowedVector[i]==true)
                            {

                                const auto omega = omegavector[omegavector_idx];omegavector_idx++;
                                vortonsList_.append
                                (
                                    L[I],
                                    locationList[i].x(),
                                    locationList[i].y(),
                                    locationList[i].z(),
                                    omega.x(),
                                    omega.y(),
                                    omega.z(),
                                    RF[I].x(),
                                    RF[I].y(),
                                    RF[I].z(),
                                    (direction_ > 0) ? x+ls : x-ls
                                );
                                j++;
                            //Info<<"vortionsList.insert"<<x<<"-"<<ls<<endl;
                            }
                        }
                }
            }
            Pout<<"The number of vortons is "<<vortonsList_.currentIdx<<endl;
            vList = vortonsList_;
        }


        //Optimized
        //Pstream::scatter(vList);

        for(label i=0;i<this->activeProcsNo.size();i++)
        {
            label dest = this->activeProcsNo[i];

            //from master to dest
            if(Pstream::myProcNo()==dest ||Pstream::master() )
            {
                this->p2pSend(Pstream::masterNo(),dest,vList);
            }
        }

        //Optimized
        Foam::decayingVortonList& VList = vList;
        if (size() > 0)
        {
            Field<vector> turbulent2(refField_.size(), pTraits<vector>::zero);
            forAll(patchField, I)
            {
                vector pt = tloc[I];
                const scalar ptx = pt.x();
                const scalar pty = pt.y();
                const scalar ptz = pt.z();

                /*for(int i=0;i<VList.currentIdx;i++)
                {
                    int idx = VList.currentIdx -1-i;
                    if (mag(VList.location(idx) - pt) < lspot(VList.length(idx))) 
                    {
                        turbulent2[I] += VList.velocityAt(pt,idx);
                    }
                }*/
                const int remain = VList.currentIdx%4;
                for(int i=0;i<VList.currentIdx-remain;i=i+4)
                {
                    int idx0 = VList.currentIdx -1-(i+0);
                    int idx1 = VList.currentIdx -1-(i+1);
                    int idx2 = VList.currentIdx -1-(i+2);
                    int idx3 = VList.currentIdx -1-(i+3);
                    bool r0 = mag(VList.location(idx0) - pt) < lspot(VList.length(idx0));
                    bool r1 = mag(VList.location(idx1) - pt) < lspot(VList.length(idx1));
                    bool r2 = mag(VList.location(idx2) - pt) < lspot(VList.length(idx2));
                    bool r3 = mag(VList.location(idx3) - pt) < lspot(VList.length(idx3));

                    if(r0||r1||r2||r3)
                    {
                            vector dv0 = pt - vector(VList.location_x_[idx0],VList.location_y_[idx0],VList.location_z_[idx0]);
                            vector dv1 = pt - vector(VList.location_x_[idx1],VList.location_y_[idx1],VList.location_z_[idx1]);
                            vector dv2 = pt - vector(VList.location_x_[idx2],VList.location_y_[idx2],VList.location_z_[idx2]);
                            vector dv3 = pt - vector(VList.location_x_[idx3],VList.location_y_[idx3],VList.location_z_[idx3]);
                            
                            scalar nrm2_0 = magSqr(dv0);
                            scalar nrm2_1 = magSqr(dv1);
                            scalar nrm2_2 = magSqr(dv2);
                            scalar nrm2_3 = magSqr(dv3);

                            vector t0 = dv0 ^ vector(VList.omega_x_[idx0],VList.omega_y_[idx0],VList.omega_z_[idx0]);
                            vector t1 = dv1 ^ vector(VList.omega_x_[idx1],VList.omega_y_[idx1],VList.omega_z_[idx1]);
                            vector t2 = dv2 ^ vector(VList.omega_x_[idx2],VList.omega_y_[idx2],VList.omega_z_[idx2]);
                            vector t3 = dv3 ^ vector(VList.omega_x_[idx3],VList.omega_y_[idx3],VList.omega_z_[idx3]);

                            //test
                            scalar re0 = -(M_PI/2)*nrm2_0/(VList.length_[idx0]*VList.length_[idx0]);
                            scalar re1 = -(M_PI/2)*nrm2_1/(VList.length_[idx1]*VList.length_[idx1]);
                            scalar re2 = -(M_PI/2)*nrm2_2/(VList.length_[idx2]*VList.length_[idx2]);
                            scalar re3 = -(M_PI/2)*nrm2_3/(VList.length_[idx3]*VList.length_[idx3]);


                            __m256d result = vec256_expd(_mm256_setr_pd(re0,re1,re2,re3));


                            scalar exp0 = (1/VList.length_[idx0])*exp(-(M_PI/2)*nrm2_0/(VList.length_[idx0]*VList.length_[idx0]));
                            scalar exp1 = (1/VList.length_[idx1])*exp(-(M_PI/2)*nrm2_1/(VList.length_[idx1]*VList.length_[idx1]));
                            scalar exp2 = (1/VList.length_[idx2])*exp(-(M_PI/2)*nrm2_2/(VList.length_[idx2]*VList.length_[idx2]));
                            scalar exp3 = (1/VList.length_[idx3])*exp(-(M_PI/2)*nrm2_3/(VList.length_[idx3]*VList.length_[idx3]));

                            scalar exp0fromVec =  _mm256_cvtsd_f64(result);

                            __m128d low = _mm256_castpd256_pd128(result);
                            scalar exp1fromVec =  _mm_cvtsd_f64(_mm_unpackhi_pd(low, low));

                            scalar exp2fromVec = _mm_cvtsd_f64(_mm256_extractf128_pd(result, 1));

                            __m128d high = _mm256_extractf128_pd(result, 1); 
                            scalar exp3fromVec = _mm_cvtsd_f64(_mm_unpackhi_pd(high, high));
                            //std::exit(0);
                            vector R0 = exp0*t0;
                            vector R1 = exp1*t1;
                            vector R2 = exp2*t2;
                            vector R3 = exp3*t3;
                            //vector R0 = exp0fromVec*t0*(1/VList.length_[idx0]);
                            //vector R1 = exp1fromVec*t1*(1/VList.length_[idx1]);
                            //vector R2 = exp2fromVec*t2*(1/VList.length_[idx2]);
                            //vector R3 = exp3fromVec*t3*(1/VList.length_[idx3]);
                        if (r0) 
                        {
                            turbulent2[I] += R0;
                        }
                        if (r1) 
                        {
                            turbulent2[I] += R1;
                        }
                        if (r2) 
                        {
                            turbulent2[I] += R2;
                        }
                        if (r3) 
                        {
                            turbulent2[I] += R3;
                        }
                    }

                }
                for(int i=VList.currentIdx-remain;i<VList.currentIdx;i=i+1)
                {
                    int idx = VList.currentIdx -1-i;
                    if (mag(VList.location(idx) - pt) < lspot(VList.length(idx))) 
                    {
                        turbulent2[I] += VList.velocityAt(pt,idx);
                    }
                }
            }



            this->R_2 = ((indOpt - 1.0)/indOpt)*this->R_2 + (1.0/indOpt)*sqr(turbulent2);
            Field<tensor> C_2(R_2.size(), pTraits<tensor>::zero);
            
            //Optimized
            forAll(C_2, I)
            {
                C_2[I].xx() = 1.0;
                C_2[I].yy() = 1.0;
                C_2[I].zz() = 1.0;
            }
        
            
            //Optimized
            forAll(R_2, I)
            {
                scalar D1 = R_2[I].xx();
                
                if (D1 > 0)
                {
                    C_2[I].xx() = 1.0/sqrt(D1);
                }

        
                scalar D2 = R_2[I].xx()*R_2[I].yy() - R_2[I].xy()*R_2[I].xy();
                if (D1 > 0 && D2 > 0)
                {
                    
                    C_2[I].yx() = -R_2[I].xy()/sqrt(D1*D2);// or =0
                    C_2[I].yy() = sqrt(D1/D2);            // or =1
                }

                scalar D3 = det(R_2[I]);
                if (D2 > 0 && D3 > 0)
                {
                    C_2[I].zx() = (R_2[I].xy()*R_2[I].yz()-R_2[I].yy()*R_2[I].xz())/sqrt(D2*D3);  // or=0
                    C_2[I].zy() = -(R_2[I].xx()*R_2[I].yz()-R_2[I].xz()*R_2[I].xy())/sqrt(D2*D3); // or=0
                    C_2[I].zz() = sqrt(D2/D3);// or=1
                }

            }

            indOpt++;
            //Optimized
            turbulent2 = C_2&turbulent2;

            turbulent2 = Lund_&turbulent2;

            fixedValueFvPatchField<vector>::operator==(refField_+ turbulent2);
            TurbulentOpt = turbulent2;

        }

        if (Pstream::master())
        {

            const auto dt = this->db().time().deltaT().value();
            for(int i=0;i<vortonsList_.currentIdx;i++)
            {
                vortonsList_.location_x_[i] += vortonsList_.velocity_x_[i]*dt;
            }
        
            //Optimized
            int write = 0;
            for (int read = 0; read < vortonsList_.currentIdx; ++read)
            {
                const auto p = vortonsList_.location_x_[read];
                const auto xmax = vortonsList_.xmax(read);
                //const auto& p = vortons_[read];


                bool keep;
                if (direction_ > 0)
                {
                    keep = (p <= xmax);
                }
                else
                {
                    keep = (p >= xmax);  
                }

                if (keep)
                {
                    //vortons_[write] = p;
                    vortonsList_.length_[write] = vortonsList_.length_[read];
                    vortonsList_.location_x_[write] = vortonsList_.location_x_[read];
                    vortonsList_.location_y_[write] = vortonsList_.location_y_[read];
                    vortonsList_.location_z_[write] = vortonsList_.location_z_[read];
                    vortonsList_.omega_x_[write] = vortonsList_.omega_x_[read];
                    vortonsList_.omega_y_[write] = vortonsList_.omega_y_[read];
                    vortonsList_.omega_z_[write] = vortonsList_.omega_z_[read];
                    vortonsList_.velocity_x_[write] = vortonsList_.velocity_x_[read];
                    vortonsList_.velocity_y_[write] = vortonsList_.velocity_y_[read];
                    vortonsList_.velocity_z_[write] = vortonsList_.velocity_z_[read];
                    vortonsList_.xmax_[write] = vortonsList_.xmax_[read];
                    write++;
                }
            }

            vortonsList_.currentIdx = write;
            Pout<<"Finishing inflgen, time = "<<this->db().time().elapsedClockTime()<<" s"<<endl;


        }
        auto duration = (std::chrono::duration_cast<std::chrono::microseconds>
                        (std::chrono::high_resolution_clock::now()-Start));
        Info<<" inflow generator doUpdate time = "<<duration.count()<<endl;     
    }


//****************************Comparison*********************************** */

    //for(int i=0;i<allowedForOpt.size();i++)
    {
        //Info<<allowedForOpt[i]-allowedForStd[i]<<endl;
    }


    //for(int i =0;i<vBack.size();i++)
    {
        /*int idx = vBack.size()-1-i;
        //int idx =i;
        Info<<
        " length: "<<vBack[i].length()-vListBack.length(idx)<<
        " velocity x: "<<vBack[i].velocity().x()-vListBack.velocity_x_[idx]<<
        " velocity y: "<<vBack[i].velocity().y()-vListBack.velocity_y_[idx]<<
        " velocity z: "<<vBack[i].velocity().z()-vListBack.velocity_z_[idx]<<

        " omega x: "<<vBack[i].omega().x()-vListBack.omega_x_[idx]<<
        " omega y: "<<vBack[i].omega().y()-vListBack.omega_y_[idx]<<
        " omega z: "<<vBack[i].omega().z()-vListBack.omega_z_[idx]<<

        " location x: "<<vBack[i].location().x()-vListBack.location_x_[idx]<<
        " location y: "<<vBack[i].location().y()-vListBack.location_y_[idx]<<
        " location z: "<<vBack[i].location().z()-vListBack.location_z_[idx]<<
        endl;*/
    }
    //Info<<vBack.size()-vListBack.currentIdx<<endl;


    // Due to the usage of vectorized exponential function, the 
    // float number cannot be the exactely same

    /*for(int i=0;i<TurbulentOpt.size();i++)
    {
        scalar relErr_x = mag(TurbulentOpt[i].x()-TurbulentStd[i].x())/(mag(TurbulentStd[i].x())+1e-300);
        scalar relErr_y = mag(TurbulentOpt[i].y()-TurbulentStd[i].y())/(mag(TurbulentStd[i].y())+1e-300);
        scalar relErr_z = mag(TurbulentOpt[i].z()-TurbulentStd[i].z())/(mag(TurbulentStd[i].z())+1e-300);
        if(relErr_x>1e-8 ||relErr_y>1e-8||relErr_z>1e-8)
        {
            Info<<Foam::SMALL<<endl;
            Info<<i<<endl;
            Info<<relErr_x<<" "<<relErr_y<<" "<<relErr_z<<endl;
            Info<<TurbulentOpt[i]<<endl;
            Info<<TurbulentStd[i]<<endl;
            FatalErrorInFunction
            << "turbulent generated by optimized implementation and standard implementation is inconsistent"<< 
            abort(FatalError);
        }

    }*/

    if(TurbulentOpt!=TurbulentStd)
    {
        FatalErrorInFunction
        << "turbulent generated by optimized implementation and standard implementation is inconsistent"<< 
        abort(FatalError);
    }
    //std::exit(0);

}

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        decayingTurbulenceFvPatchVectorField
    );
}

template<class Type>
void Foam::decayingTurbulenceFvPatchVectorField::p2pSend(label src,label dest,Type& data)
{
    if(src==dest)
    {
        return;
    }
    DynamicList<char> sendBuffer_(0);
    DynamicList<char> recvBuffer_(0);
    std::streamsize recvBufferSize_(0);
    std::streamsize sendBufferSize_(0);
    label buffPostion_=0;

    label startOfRequests0 = Pstream::nRequests();

    if(Pstream::myProcNo()==src)
    {
        // Create a stream for MPI communication
        UOPstream stream(
                            Pstream::commsTypes::nonBlocking, 
                            dest, 
                            sendBuffer_,
                            UPstream::msgType(),
                            UPstream::worldComm,
                            false//must be false to avoid send at destruct
                        );
        stream << data;

        sendBufferSize_=(sendBuffer_.byteSize());
        if(
            !UOPstream::write
            (
                UPstream::commsTypes::nonBlocking,
                dest,
                reinterpret_cast<const char*>(&sendBufferSize_),
                sizeof(std::streamsize),
                UPstream::msgType(),
                UPstream::worldComm
            )
        ){  FatalErrorInFunction
            << "UOPstream::write failed!"
            << Foam::abort(FatalError);}
    }

    if(Pstream::myProcNo()==dest)
    {
        UIPstream::read
        (
            UPstream::commsTypes::nonBlocking,
            src,
            reinterpret_cast<char*>(&recvBufferSize_),
            sizeof(std::streamsize),
            UPstream::msgType(),
            UPstream::worldComm
        );
    }
    Pstream::waitRequests(startOfRequests0);


    label startOfRequests1 = Pstream::nRequests();
    if(Pstream::myProcNo()==src)
    {
        if(
            !UOPstream::write
            (
                UPstream::commsTypes::nonBlocking,
                dest,
                reinterpret_cast<const char*>(sendBuffer_.begin()),
                sendBuffer_.size()*sizeof(char),
                UPstream::msgType(),
                UPstream::worldComm
            )
        ){  FatalErrorInFunction
            << "UOPstream::write failed!"
            << Foam::abort(FatalError);}
    }
    if(Pstream::myProcNo()==dest)
    {
        recvBuffer_.setSize(recvBufferSize_);
        UIPstream::read
        (
            UPstream::commsTypes::nonBlocking,
            src,
            reinterpret_cast<char*>(recvBuffer_.begin()),
            recvBufferSize_*sizeof(char),
            UPstream::msgType(),
            UPstream::worldComm
        );
    }

    Pstream::waitRequests(startOfRequests1);
    if(Pstream::myProcNo()==dest)
    {
        UIPstream stream(
                            Pstream::commsTypes::nonBlocking,
                            src, 
                            recvBuffer_,
                            buffPostion_,
                            UPstream::msgType(),
                            UPstream::worldComm,
                            true
                        );
        Type receivedData(stream);
        data = receivedData;
    }
}