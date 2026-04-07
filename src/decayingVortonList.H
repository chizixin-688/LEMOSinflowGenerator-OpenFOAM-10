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


#include "fixedValueFvPatchFields.H"
#include "List.H"
namespace Foam
{

class decayingVortonList;

bool operator==(const decayingVortonList&, const decayingVortonList&);
bool operator!=(const decayingVortonList&, const decayingVortonList&);

Istream& operator >> (Istream& is, decayingVortonList& data);
Ostream& operator << (Ostream& os, const decayingVortonList& data);

class decayingVortonList
{

private:
public:
    //List length_;
    //vector location_;
    //vector omega_;
    //vector velocity_;
    //scalar xmax_;
    label currentIdx;
    List<scalar> length_;
    List<scalar> location_x_;
    List<scalar> location_y_;
    List<scalar> location_z_;
    List<scalar> omega_x_;
    List<scalar> omega_y_;
    List<scalar> omega_z_;
    List<scalar> velocity_x_;
    List<scalar> velocity_y_;
    List<scalar> velocity_z_;
    List<scalar> xmax_;


  

//  constructor

    decayingVortonList(); 
    
    decayingVortonList(Istream& s);
    
    // Construct the object, and omega is randomly generated, use append instead of this
    /*decayingVortonList(scalar length, const vector& location, const vector& velocity, scalar xmax);
    */
    // Reverse memory when constructing
    decayingVortonList(int N); 

//  New
    //static autoPtr<decayingVortonList> New(Istream& s);
    

//  Member function

    autoPtr<decayingVortonList> clone() const;



    void append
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
    );
    
    void append
    (
        scalar length,
        scalar location_x,
        scalar location_y,
        scalar location_z,
        scalar velocity_x,
        scalar velocity_y,
        scalar velocity_z,
        scalar xmax
    );

    //const vector& location() const { return location_; }
    const vector location(int i) const { return vector(this->location_x_[i],this->location_y_[i],this->location_z_[i]); }

    //const vector& velocity() const { return velocity_; }
    const vector velocity(int i) const { return vector(this->velocity_x_[i],this->velocity_y_[i],this->velocity_z_[i]); }

    //const vector& velocity() const { return velocity_; }
    const vector omega(int i) const { return vector(this->omega_x_[i],this->omega_y_[i],this->omega_z_[i]); }

    //scalar length() const { return length_; }
    inline scalar length(int i) const { return this->length_[i]; }

    //scalar lspot() const { return 3*length_; }
    inline scalar lspot(int i) const { return 3*this->length_[i]; }

    //scalar xmax() const { return xmax_; }
    inline scalar xmax(int i) const { return this->xmax_[i]; }

    //vector velocityAt(const vector& v) const;
    vector velocityAt(const vector& v,int i) const;

    static autoPtr<decayingVortonList> New(Istream& s);

    void velocityAt
    (
        double* __restrict__ vx, 
        double* __restrict__ vy, 
        double* __restrict__ vz, 
        double* __restrict__ Ux, 
        double* __restrict__ Uy, 
        double* __restrict__ Uz, 
        int N
    ) const;
    
    //void move(scalar dt) { location_ += vector(velocity_.x(), 0, 0)*dt; }
    void move2(scalar dt);

    void reverse();

//  Member operator
    void operator=(const decayingVortonList& vt);
    
    bool operator!=(const decayingVortonList& vt) const;

    friend Ostream& operator<<(Ostream& s, const decayingVortonList& vt);
    
    friend Istream& operator>>(Istream& s, decayingVortonList& vt);

        inline friend bool operator==(const decayingVortonList&, const decayingVortonList&);
        inline friend bool operator!=(const decayingVortonList&, const decayingVortonList&);
    
};

//- inline operator
inline bool operator==(const decayingVortonList& data1, const decayingVortonList& data2)
{
    return
            (data2.currentIdx   == data1.currentIdx)   &&
            (data2.length_   == data1.length_)   && 
           (data2.location_x_ == data1.location_x_) && 
           (data2.location_y_ == data1.location_y_) && 
           (data2.location_z_ == data1.location_z_) && 
           (data2.omega_x_    == data1.omega_x_)    && 
           (data2.omega_y_    == data1.omega_y_)    && 
           (data2.omega_z_    == data1.omega_z_)    &&
           (data2.velocity_x_ == data1.velocity_x_) && 
           (data2.velocity_y_ == data1.velocity_y_) && 
           (data2.velocity_z_ == data1.velocity_z_) && 
           (data2.xmax_     == data1.xmax_);
}

inline bool operator!=(const decayingVortonList& data1, const decayingVortonList& data2)
{
    return !(data1==data2);
}

}
