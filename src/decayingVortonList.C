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


#include "decayingVortonList.H"
#include "Random.H"

extern Foam::Random ranGen;

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
decayingVortonList::decayingVortonList()
:
    currentIdx(0),
    length_(0),
    location_x_(0),
    location_y_(0),
    location_z_(0),
    omega_x_(0),
    omega_y_(0),
    omega_z_(0),
    velocity_x_(0),
    velocity_y_(0),
    velocity_z_(0),
    xmax_(0)
{

}

//constructor
decayingVortonList::decayingVortonList(Istream& is)
{
    is >> this->currentIdx;
    is >> this->length_;
    is >> this->location_x_;
    is >> this->location_y_;
    is >> this->location_z_;

    is >> this->omega_x_;
    is >> this->omega_y_;
    is >> this->omega_z_;

    is >> this->velocity_x_;
    is >> this->velocity_y_;
    is >> this->velocity_z_;

    is >> this->xmax_;

}

//constructor
/*decayingVortonList::decayingVortonList(scalar length, const vector& location, const vector& velocity, scalar xmax)
:
    length_  (length),
    location_(location),
    omega_   (pTraits<vector>::zero),
    velocity_(velocity),
    xmax_    (xmax)
{
    vector omg = 2*ranGen.vector01() - pTraits<vector>::one;
    omega_     = omg/mag(omg);
}*/

//constructor
decayingVortonList::decayingVortonList(int N)
:
    currentIdx(0),
    length_(N),
    location_x_(N),
    location_y_(N),
    location_z_(N),
    omega_x_(N),
    omega_y_(N),
    omega_z_(N),
    velocity_x_(N),
    velocity_y_(N),
    velocity_z_(N),
    xmax_(N)
{

}


//New
/*autoPtr<decayingVortonList> decayingVortonList::New(Istream& s)
{
    Info<<"reading"<<endl;
    return autoPtr<decayingVortonList>(new decayingVortonList(s));
}*/

//member function
void decayingVortonList::append
(
    scalar length,
    scalar location_x,
    scalar location_y,
    scalar location_z,
    scalar omega_x,
    scalar omega_y,
    scalar omega_z,
    scalar velocity_x,
    scalar velocity_y,
    scalar velocity_z,
    scalar xmax
)
{
    if(this->length_.size() > this->currentIdx)
    {
        this->length_[currentIdx] = length;
        this->location_x_[currentIdx]=location_x;
        this->location_y_[currentIdx]=location_y;
        this->location_z_[currentIdx]=location_z;
        this->omega_x_[currentIdx]=omega_x;
        this->omega_y_[currentIdx]=omega_y;
        this->omega_z_[currentIdx]=omega_z;
        this->velocity_x_[currentIdx]=velocity_x;
        this->velocity_y_[currentIdx]=velocity_y;
        this->velocity_z_[currentIdx]=velocity_z;
        this->xmax_[currentIdx]=xmax;
        this->currentIdx++;
    }
    else
    {
        //expansion
        const int targetSize = 2*this->currentIdx+1;

        this->length_.resize(targetSize);
        this->location_x_.resize(targetSize);
        this->location_y_.resize(targetSize);
        this->location_z_.resize(targetSize);
        this->omega_x_.resize(targetSize);
        this->omega_y_.resize(targetSize);
        this->omega_z_.resize(targetSize);
        this->velocity_x_.resize(targetSize);
        this->velocity_y_.resize(targetSize);
        this->velocity_z_.resize(targetSize);
        this->xmax_.resize(targetSize);

        this->length_[currentIdx] = length;
        this->location_x_[currentIdx]=location_x;
        this->location_y_[currentIdx]=location_y;
        this->location_z_[currentIdx]=location_z;
        this->omega_x_[currentIdx]=omega_x;
        this->omega_y_[currentIdx]=omega_y;
        this->omega_z_[currentIdx]=omega_z;
        this->velocity_x_[currentIdx]=velocity_x;
        this->velocity_y_[currentIdx]=velocity_y;
        this->velocity_z_[currentIdx]=velocity_z;
        this->xmax_[currentIdx]=xmax;
        this->currentIdx++;
    }

}

//member function
void decayingVortonList::append
(
    scalar length,
    scalar location_x,
    scalar location_y,
    scalar location_z,
    scalar velocity_x,
    scalar velocity_y,
    scalar velocity_z,
    scalar xmax
)
{
    if(this->length_.size() > this->currentIdx)
    {
        this->length_[currentIdx] = length;
        this->location_x_[currentIdx]=location_x;
        this->location_y_[currentIdx]=location_y;
        this->location_z_[currentIdx]=location_z;


        vector omg = 2*ranGen.sample01<vector>() - pTraits<vector>::one;
        vector omega_     = omg/mag(omg);
        this->omega_x_[currentIdx]=omega_.x();
        this->omega_y_[currentIdx]=omega_.y();
        this->omega_z_[currentIdx]=omega_.z();

        this->velocity_x_[currentIdx]=velocity_x;
        this->velocity_y_[currentIdx]=velocity_y;
        this->velocity_z_[currentIdx]=velocity_z;
        this->xmax_[currentIdx]=xmax;
        this->currentIdx++;
    }
    else
    {
        //expansion
        const int targetSize = 2*this->currentIdx+1;
        this->length_.resize(targetSize);
        this->location_x_.resize(targetSize);
        this->location_y_.resize(targetSize);
        this->location_z_.resize(targetSize);
        this->omega_x_.resize(targetSize);
        this->omega_y_.resize(targetSize);
        this->omega_z_.resize(targetSize);
        this->velocity_x_.resize(targetSize);
        this->velocity_y_.resize(targetSize);
        this->velocity_z_.resize(targetSize);
        this->xmax_.resize(targetSize);

        this->length_[currentIdx] = length;
        this->location_x_[currentIdx]=location_x;
        this->location_y_[currentIdx]=location_y;
        this->location_z_[currentIdx]=location_z;
        vector omg = 2*ranGen.sample01<vector>() - pTraits<vector>::one;
        vector omega_     = omg/mag(omg);
        this->omega_x_[currentIdx]=omega_.x();
        this->omega_y_[currentIdx]=omega_.y();
        this->omega_z_[currentIdx]=omega_.z();
        this->velocity_x_[currentIdx]=velocity_x;
        this->velocity_y_[currentIdx]=velocity_y;
        this->velocity_z_[currentIdx]=velocity_z;
        this->xmax_[currentIdx]=xmax;
        currentIdx++;
    }
}

void decayingVortonList::move2
(
    scalar dt
)
{

    //location_ += vector(velocity_.x(), 0, 0)*dt;
    for(int i=0;i<this->currentIdx;i++)
    {
        this->location_x_[i] += this->velocity_x_[i]*dt;
    }
}


vector decayingVortonList::velocityAt(const vector& v, int i) const
{
    vector dv = v - vector(this->location_x_[i],this->location_y_[i],this->location_z_[i]);

    scalar nrm2 = magSqr(dv);
    vector t = dv ^ vector(this->omega_x_[i],this->omega_y_[i],this->omega_z_[i]);
    return (1/this->length_[i])*exp(-(M_PI/2)*nrm2/(this->length_[i]*this->length_[i]))*t;
}

void decayingVortonList::velocityAt
(
    double* __restrict__ vx, 
    double* __restrict__ vy, 
    double* __restrict__ vz, 
    double* __restrict__ Ux, 
    double* __restrict__ Uy, 
    double* __restrict__ Uz, 
    int N
)
const
{
    for(int i=0;i<N;i++)
    {
        //vector dv = v - location_;
        double dvx = vx[i] - this->location_x_[i];
        double dvy = vy[i] - this->location_y_[i];
        double dvz = vz[i] - this->location_z_[i];

        //scalar nrm2 = magSqr(dv);
        double nrm2 = (dvx*dvx+dvy*dvy+dvz*dvz);

        //vector t = dv ^ omega_;
        double omegax = this->omega_x_[i];
        double omegay = this->omega_y_[i];
        double omegaz = this->omega_z_[i];
        double tx = dvy*omegaz-dvz*omegay;
        double ty = dvz*omegax-dvx*omegaz;
        double tz = dvx*omegay-dvy*omegax;

        //r = (1/length_)*exp(-(M_PI/2)*nrm2/(length_*length_))*t;
        double rlength = 1.0/length_[i];
        double r = rlength*exp(-(M_PI/2)*nrm2*rlength*rlength);
        Ux[i] = r*tx;
        Uy[i] = r*ty;
        Uz[i] = r*tz;
    }
}

autoPtr<decayingVortonList> decayingVortonList::New(Istream& s)
{
    Info<<"reading"<<endl;
    return autoPtr<decayingVortonList>(new decayingVortonList(s));
}


void decayingVortonList::operator=(const decayingVortonList& vt)
{
    if (this == &vt)
    {
        FatalErrorIn("decaying::operator=(const decaying&)")<< "Attempted assignment to self"<<abort(FatalError);
    }

    this->currentIdx   = vt.currentIdx;
    this->length_   = vt.length_;
    this->location_x_ = vt.location_x_;
    this->location_y_ = vt.location_y_;
    this->location_z_ = vt.location_z_;

    this->omega_x_    = vt.omega_x_;
    this->omega_y_    = vt.omega_y_;
    this->omega_z_    = vt.omega_z_;

    this->velocity_x_ = vt.velocity_x_;
    this->velocity_y_ = vt.velocity_y_;
    this->velocity_z_ = vt.velocity_z_;

    this->xmax_     = vt.xmax_;
}

bool decayingVortonList::operator!=(const decayingVortonList& vt) const
{
    return  (this->currentIdx   != vt.currentIdx)   ||
            (this->length_   != vt.length_)   || 
           (this->location_x_ != vt.location_x_) || 
           (this->location_y_ != vt.location_y_) || 
           (this->location_z_ != vt.location_z_) || 
           (this->omega_x_    != vt.omega_x_)    || 
           (this->omega_y_    != vt.omega_y_)    || 
           (this->omega_z_    != vt.omega_z_)    ||
           (this->velocity_x_ != vt.velocity_x_) || 
           (this->velocity_y_ != vt.velocity_y_) || 
           (this->velocity_z_ != vt.velocity_z_) || 
           (this->xmax_     != vt.xmax_);
}


void decayingVortonList::reverse()
{

    List<scalar> result0 = this->length_ ;
    List<scalar> result1 = this->location_x_;
    List<scalar> result2 = this->location_y_;
    List<scalar> result3 = this->location_z_;

    List<scalar> result4 = this->omega_x_;
    List<scalar> result5 = this->omega_y_;
    List<scalar> result6 = this->omega_z_;

    List<scalar> result7 = this->velocity_x_;
    List<scalar> result8 = this->velocity_y_;
    List<scalar> result9 = this->velocity_z_;

    List<scalar> result10 = this->xmax_;

    label n = this->currentIdx;
    for (label i = 0; i < n; i++)
    {
        this->length_[i] = result0[n-1-i];
        this->location_x_[i] = result1[n-1-i];
        this->location_y_[i] = result2[n-1-i];
        this->location_z_[i] = result3[n-1-i];
        this->omega_x_[i] = result4[n-1-i];
        this->omega_y_[i] = result5[n-1-i];
        this->omega_z_[i] = result6[n-1-i];
        this->velocity_x_[i] = result7[n-1-i];
        this->velocity_y_[i] = result8[n-1-i];
        this->velocity_z_[i] = result9[n-1-i];
        this->xmax_[i] = result10[n-1-i];
    }

}
Ostream& operator<<(Ostream& os, const decayingVortonList& vt)
{
//Pout << "operator<< called" << endl;
    os<<vt.currentIdx
    <<vt.length_
    <<vt.location_x_
    <<vt.location_y_
    <<vt.location_z_
    <<vt.omega_x_
    <<vt.omega_y_
    <<vt.omega_z_
    <<vt.velocity_x_
    <<vt.velocity_y_
    <<vt.velocity_z_
    <<vt.xmax_;
    
    return os;
}

Istream& operator>>(Istream& is, decayingVortonList& vt)
{
//Pout << "operator>> called" << endl;

    is>>vt.currentIdx;
    is>>vt.length_;
    is>>vt.location_x_;
    is>>vt.location_y_;
    is>>vt.location_z_;
    is>>vt.omega_x_;
    is>>vt.omega_y_;
    is>>vt.omega_z_;
    is>>vt.velocity_x_;
    is>>vt.velocity_y_;
    is>>vt.velocity_z_;
    is>>vt.xmax_;
//Pout << vt.currentIdx << endl;
//Pout << vt.length_.size() << endl;
    return is;
}

}
