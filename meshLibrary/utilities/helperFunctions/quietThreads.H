/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    StokesMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with StokesMesh.  If not, see <http://www.gnu.org/licenses/>.

Description
    Threads that soon go to sleep while they wait for the others.

    GNU's OpenMP lets a waiting thread spin, 300000 times, in case its next
    work comes soon. The meshers wait tens of thousands of times. As soon as
    another program wants one of the processors, the threads that wait hold
    the processor that the last one working needs, and a mesh of one second
    takes more than a minute.

    Spinning 3000 times is enough to catch the work that does come soon.
    Measured with four threads on four cores, 2027-01-02: 0.85 s against
    0.84 s with nothing else running, 3.0 s against 82 s with other programs.
    Threads that sleep at once take 2.0 s with nothing else running.

    The runtime reads the setting when it is loaded, before main. The program
    therefore sets it and starts itself again, once, in the same process. A
    setting made by the person running it is left as it is.

\*---------------------------------------------------------------------------*/

#ifndef quietThreads_H
#define quietThreads_H

#ifdef __linux__
#include <cstdlib>
#include <unistd.h>
#endif

namespace Foam
{

//- call it first in main, before MPI starts
inline void quietThreads(char* argv[])
{
    # ifdef __linux__
    if( getenv("OMP_WAIT_POLICY") || getenv("GOMP_SPINCOUNT") )
        return;

    if( setenv("GOMP_SPINCOUNT", "3000", 1) == 0 )
        execv("/proc/self/exe", argv);

    //- it goes on with threads that spin for long where it cannot start again
    # else
    (void)argv;
    # endif
}

} // End namespace Foam

#endif
