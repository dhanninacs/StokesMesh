/*---------------------------------------------------------------------------*\
License
    This file is part of StokesMesh, a fork of cfMesh.

    StokesMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version. See the file COPYING.

Class
    Foam::diagnosticFile

Description
    A file only a developer of the mesher reads. It is written into the case
    when the environment variable STOKESMESH_DIAGNOSTICS is set to anything
    but 0, and otherwise not created: what is sent to it is dropped.

\*---------------------------------------------------------------------------*/

#ifndef diagnosticFile_H
#define diagnosticFile_H

#include "OFstream.H"

#include <cstdlib>
#include <cstring>

namespace Foam
{

class diagnosticFile
:
    public OFstream
{
public:

    //- Whether the mesher's own diagnostics are wanted
    static bool enabled()
    {
        static const char* const value = std::getenv("STOKESMESH_DIAGNOSTICS");
        return value && *value && std::strcmp(value, "0") != 0;
    }

    //- An unopened stream drops all output, on every system
    explicit diagnosticFile(const fileName& name)
    :
        OFstream(enabled() ? name : fileName())
    {}
};

} // End namespace Foam

#endif

// ************************************************************************* //
