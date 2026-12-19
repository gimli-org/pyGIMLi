#!/usr/bin/env bash

BOOST_VERSION_DEFAULT=1.86.0

BOOST_URL=http://sourceforge.net/projects/boost/files/boost/
#https://archives.boost.io/release/1.86.0/source/boost_1_86_0.tar.gz

TRIANGLE_URL=http://www.netlib.org/voronoi/

# Give up soon if a server does not answer (wget retries 20 times by default)
WGET="wget --tries=3 --dns-timeout=10 --connect-timeout=10 --read-timeout=60"

CASTXML_URL=https://github.com/CastXML/CastXML.git
#CASTXML_REV=d5934bd08651dbda95a65ccadcc5f39637d7bc59 #current functional
#CASTXML_REV=9d7a46d639ce921b8ddd36ecaa23c567d003294a #last functional

#CASTXML_BIN_WIN=https://github.com/CastXML/CastXMLSuperbuild/releases/download/v0.6.5/castxml-windows.zip
CASTXML_BIN_WIN=https://github.com/CastXML/CastXMLSuperbuild/releases/download/v2026.01.30/castxml-windows-win11-amd64.zip

if [[ $(uname -m) == 'arm64' ]]; then
    # ARM means new Apple M chips
    CASTXML_BIN_MAC_NAME="castxml-macos-15-arm64.tar.gz"
else
    CASTXML_BIN_MAC_NAME="castxml-macos-15-intel-x86_64.tar.gz"
fi
CASTXML_BIN_MAC=https://github.com/CastXML/CastXMLSuperbuild/releases/download/v2026.01.30/$CASTXML_BIN_MAC_NAME

#.. needs testing
# Check for updates https://github.com/CastXML/CastXMLSuperbuild/releases/tag/v0.6.5
CASTXML_BIN_LINUX=https://github.com/CastXML/CastXMLSuperbuild/releases/download/v0.6.5/


### START # not in use anymore due to system packages .. should be removed
### not in use anymore due to system openblas .. should be removed

PYGCCXML_URL=https://github.com/CastXML/pygccxml
PYGCCXML_REV=v2.2.1

# old bitbucked project not working anymore and moved to github
# PYPLUSPLUS_URL=https://bitbucket.org/ompl/pyplusplus
# PYPLUSPLUS_REV=1e30641 # tag 1.8.3 for py3.8
PYPLUSPLUS_URL=https://github.com/ompl/pyplusplus
PYPLUSPLUS_REV=1.8.5

CPPUNIT_URL=http://svn.code.sf.net/p/cppunit/code/trunk

### END # not in use anymore due to system packages .. should be removed


function green(){
    # green message
    echo -e '\033[0;32m'$1'\033[0m'
}

function blue(){
    # blue message
    echo -e '\033[0;34;49m'$1'\033[0m'
}

function yellow(){
    # yellow message
    echo -e '\033[0;33;49m'$1'\033[0m'
}

function red(){
    # red message
    echo -e '\033[0;31;49m'$1'\033[0m'
}


checkTOOLSET(){
    echo "checkTOOLSET:" $TOOLSET $SYSTEM
    if [ "$TOOLSET" == "none" ]; then
        echo "No TOOLSET set .. using default gcc"
        echo "OS:" $OS

        # Windows_NT is set by the system, Windows by .workflow.sh
        if [ "$OS" == "Windows_NT" -o "$OS" == "Windows" ]; then
            SYSTEM=WIN
        else
            SYSTEM=UNIX
        fi
        echo "SYSTEM:" $SYSTEM

        SetGCC_TOOLSET

    elif [ "$TOOLSET" == "clang" ]; then
        SetCLANG_TOOLSET
    fi

    needPYTHON

    SRC_DIR=$GIMLI_PREFIX/src
    mkdir -p $SRC_DIR

    if [ -z "$TARGETNAME" ]; then
        TARGETNAME=-$TOOLSET-$ADDRESSMODEL
    fi

    BUILD_DIR=$GIMLI_PREFIX/build$TARGETNAME
    mkdir -p $BUILD_DIR

    DIST_DIR=$GIMLI_PREFIX/dist$TARGETNAME
    mkdir -p $DIST_DIR

    BUILDSCRIPT_HOME=${0%/*}

    echo "##################################################################################################"
    echo "SYSTEM: $SYSTEM"
    echo "USING TOOLSET=$TOOLSET and CMAKE_GENERATOR=$CMAKE_GENERATOR, PARRALELBUILD: $PARALLEL_BUILD"
    echo "ADDRESSMODEL = $ADDRESSMODEL"
    echo "PYTHON       = $PYTHONEXE"
    echo "Version      = $PYTHONVERSION"
    echo "SRC_DIR      = $SRC_DIR"
    echo "BUILD_DIR    = $BUILD_DIR"
    echo "DIST_DIR     = $DIST_DIR"
    echo "##################################################################################################"
}
SetMSVC_TOOLSET(){
    TOOLSET=vc10
    SYSTEM=WIN
    export PATH=/C/Program\ Files\ \(x86\)/Microsoft\ Visual\ Studio\ 10.0/VC/bin/:$PATH
    export PATH=/C/Program\ Files\ \(x86\)/Microsoft\ Visual\ Studio\ 10.0/Common7/IDE/:$PATH
    CMAKE_GENERATOR='Visual Studio 10'
    COMPILER='msvc-10.0'
    ADDRESSMODEL=32
    CPUCOUNT=1
}
SetGCC_TOOLSET(){
    needGCC
    TOOLSET=GNU-`gcc -dumpversion`
    B2TOOLSET=''
    MAKE=make

    echo "OS:" $OS
    echo "OSTYPE:" $OSTYPE
    echo "MSTYPE:" $MSYSTEM

    if [ "$OS" == "Windows_NT" -o "$OS" == "Windows" -o "$OSTYPE" == "msys" -o "$MSYSTEM" == "MINGW32" ]; then
        #CMAKE_GENERATOR='MSYS Makefiles'
        CMAKE_GENERATOR='Unix Makefiles'
        #CMAKE_GENERATOR='MinGW Makefiles'
        SYSTEM=WIN
        B2TOOLSET=mingw
        B2TOOLSET=gcc
        #MAKE=mingw32-make
    elif [ $(uname) == "Darwin" ]; then
        CMAKE_GENERATOR='Unix Makefiles'
        SYSTEM=MAC
    else
        CMAKE_GENERATOR='Unix Makefiles'
        SYSTEM=UNIX
    fi

    CMAKE_MAKE=$MAKE
    COMPILER='gcc'
    GCCVER=`gcc -dumpmachine`-`gcc -dumpversion`
    GCCARCH=`gcc -dumpmachine`
    CPUCOUNT=$PARALLEL_BUILD
    [ -f /proc/cpuinfo ] && CPUCOUNT=`cat /proc/cpuinfo | awk '/^processor/{print $3}' | tail -1`
    [ "$CPUCOUNT" == 0 ] && CPUCOUNT=$PARALLEL_BUILD

    if [ "$GCCARCH" == "mingw32" -o "$GCCARCH" == "i686" -o "$GCCARCH" == "i686-pc-msys" -o "$GCCARCH" == "i686-w64-mingw32" ]; then
        ADDRESSMODEL=32
    else
        ADDRESSMODEL=64
    fi
}

getCLANG_NAME() {
    # this is probably not longer used
    if command -v clang-3.6 2>/dev/null; then
        CLANG="clang-3.6"
        CLANGPP="clang++-3.6"
    elif command -v clang-3.6.1 2>/dev/null; then
        CLANG="clang-3.6.1"
        CLANGPP="clang++-3.6.1"
    else
        CLANG="clang"
        CLANGPP="clang++"
    fi

    echo "Setting clang to: " $CLANG
}

SetCLANG_TOOLSET(){
    #needGCC
    TOOLSET=clang-`clang -dumpversion`
    B2TOOLSET='clang'
    MAKE=make

    if [ "$OSTYPE" == "msys" -o "$MSYSTEM" == "MINGW32" ]; then
        CMAKE_GENERATOR='Unix Makefiles'
        SYSTEM=WIN
    elif [ $(uname) == "Darwin" ]; then
        CMAKE_GENERATOR='Unix Makefiles'
        SYSTEM=MAC
    else
        CMAKE_GENERATOR='Unix Makefiles'
        SYSTEM=UNIX
    fi

    CMAKE_MAKE=$MAKE
    COMPILER='clang'
    GCCVER=`clang -dumpmachine`-`gcc -dumpversion`
    GCCARCH=`clang -dumpmachine`
    CPUCOUNT=$PARALLEL_BUILD
    [ -f /proc/cpuinfo ] && CPUCOUNT=`cat /proc/cpuinfo | awk '/^processor/{print $3}' | tail -1`
    [ "$CPUCOUNT" == 0 ] && CPUCOUNT=$PARALLEL_BUILD

    if [ "$GCCARCH" == "mingw32" -o "$GCCARCH" == "i686" -o "$GCCARCH" == "i686-pc-msys" -o "$GCCARCH" == "i686-w64-mingw32" ]; then
        ADDRESSMODEL=32
    else
        ADDRESSMODEL=64
    fi
}

function copySRC_From_EXT_PATH(){
    echo "GIMLI_THIRDPARTY_SRC: $GIMLI_THIRDPARTY_SRC"
    if [ ! -d $_SRC_ ]; then
        NAME=`basename $_SRC_`
        echo "BASNAME=$NAME"
        if [ ! -z $GIMLI_THIRDPARTY_SRC ]; then
            echo "checking GIMLI_THIRDPARTY_SRC: $GIMLI_THIRDPARTY_SRC/$NAME"
            if [ -d $GIMLI_THIRDPARTY_SRC/$NAME ]; then
                echo "Found external Thirdparty Sources .. using them instead of downloading."
                echo "cp -r $GIMLI_THIRDPARTY_SRC/$NAME $_SRC_"
                cp -r $GIMLI_THIRDPARTY_SRC/$NAME $_SRC_
            else
                echo ".. not found."
            fi
        else
            echo "GIMLI_THIRDPARTY_SRC no set"
        fi
    else
        echo "$_SRC_ already exists"
    fi
}

function getWITH_WGET(){

    # If first arg is a full URL pointing to a .zip file, split it into base URL and package name
    if [[ "$1" == *.zip ]]; then
        FULL_URL="$1"
        _PAC_="${FULL_URL##*/}"
        _URL_="${FULL_URL%/*}"
        _SRC_="$2"
    else
        _URL_=$1
        _SRC_=$2
        _PAC_=$3
    fi

    green "** get with wget ** " $_URL_ $_SRC_ $_PAC_
    echo "wget -nc -nd $_URL_/$_PAC_"
    echo "--------------------------------------------------"

    if [ -n "$CLEAN" ]; then
        rm -rf $_SRC_
        #rm -rf $_PAC_
    fi

    copySRC_From_EXT_PATH

    if [ ! -d $_SRC_ ]; then
        echo "Copying sources into $_SRC_"
        pushd $SRC_DIR
            if [ -f $_PAC_ ]; then
                echo "Using already downloaded $_PAC_"
            elif [[ `$WGET -S --spider $_URL_/$_PAC_  2>&1 | grep 'HTTP/1.1 200 OK'` ]]; then
                echo $_URL_/$_PAC_ " found. Downloading."
                $WGET -nc -nd $_URL_/$_PAC_ || rm -f $_PAC_ # no partial files
            else
                echo $_URL_/$_PAC_ " not found. Downloading index.html and copying to " $_PAC_
                $WGET -nc -nd $_URL_ || rm -f $_PAC_

                echo "cp download" $_PAC_
                cp download download.tar.gz
                cmake -E tar -xzf download.tar.gz
                mv $_PAC_ download.dir/
                echo "cp download.dir/$_PAC_ ."
                mv download.dir/$_PAC_ .
            fi

            if [ "${_PAC_##*.}" = "zip" ]; then
                mkdir -p $_SRC_
                pushd $_SRC_
                    cmake -E tar -xz ../$_PAC_
                popd
            else
                cmake -E tar -xzf $_PAC_
            fi
        popd
    else
        echo "Skipping .. source tree already exists. Use with CLEAN=1 if you want to force installation."
    fi

}

getWITH_GIT(){
    GIT="git"
    _URL_=$1
    _SRC_=$2
    _BRANCH_=$3

    echo "----GIT--$_URL_ -> $_SRC_ : $_BRANCH_----------------"
    echo "--------------------------------------------------"

    copySRC_From_EXT_PATH

    if ( [ -d $_SRC_ ] ); then
        pushd $_SRC_
            "$GIT" stash
            "$GIT" pull
         popd
    else
        pushd $SRC_DIR
            "$GIT" clone $_URL_ $_SRC_
        popd
    fi


    if [ -n $_BRANCH_ ]; then
        pushd $_SRC_
          echo $_SRC_ $_BRANCH_
          echo $GIT checkout --force $_BRANCH_ .
          "$GIT" checkout $_BRANCH_ .
        popd
    fi

}
needGCC(){
    HAVEGCC=1
}
needPYTHON(){

    echo "*** Need python "

    if [ "$SYSTEM" == "WIN" ]; then
        # don't check for python3 in win .. it will find msys python not anaconda
        if command -v python 2>/dev/null; then
            PYTHONEXE=python
        else
            echo "Cannot find python interpreter. Please consider install anaconda."
        fi
    else
        if command -v python3 2>/dev/null; then
            PYTHONEXE=python3
        elif command -v python 2>/dev/null; then
            PYTHONEXE=python
        else
            echo "cannot find python interpreter"
        fi
    fi

    HAVEPYTHON=1
    PYTHONVERSION=`"$PYTHONEXE" -c 'import sys; print(sys.version)'`
    PYTHONMAJOR=`"$PYTHONEXE" -c 'import sys; print(sys.version_info.major)'`
    PYTHONMINOR=`"$PYTHONEXE" -c 'import sys; print(sys.version_info.minor)'`
    echo "Python version found py" $PYTHONMAJOR $PYTHONMINOR $PYTHONVERSION

    PYTHON_HOME=`which $PYTHONEXE`
    PYTHON_HOME=${PYTHON_HOME%/*}

    echo "PYTHON HOME: $PYTHON_HOME"
    if [ $SYSTEM == "win" ]; then
        PYTHONBASE=python$PYTHONMAJOR$PYTHONMINOR
        PYTHONDLL=$PYTHON_HOME/$PYTHONBASE.dll
        PYTHONLIB=$PYTHON_HOME/libs/lib$PYTHONBASE.a
        echo "looking for $PYTHONLIB"

        if [ ! -f $PYTHONLIB ]; then
            echo "creating"
            gendef.exe $PYTHONDLL
            dlltool.exe --dllname $PYTHONDLL --def $PYTHONBASE.def --output-lib $PYTHONLIB
            rm $PYTHONBASE.def
        else
            echo "found, ok: $PYTHONLIB "
        fi
    fi
}
cmakeBuild(){
    _SRC_=$1
    _BUILD_=$2
    _DIST_=$3
    _EXTRA_=$4

    echo "SRC" $_SRC_
    mkBuildDIR $_BUILD_
    pushd $_BUILD_
        echo "SRC" $_SRC_
        cmake $_SRC_ -G "$CMAKE_GENERATOR" \
             -DCMAKE_MAKE_PROGRAM=$CMAKE_MAKE \
            -DCMAKE_INSTALL_PREFIX=$_DIST_ $_EXTRA_

        #make -j$PARALLEL_BUILD install
        cmake --build . --config release --target install -- -j$PARALLEL_BUILD
    popd
}
mkBuildDIR(){
    _BUILDMB_=$1
    _SRCMB_=$2
    _FORCEMB_=$3
    if [ -n "$CLEAN" -o -n "$_FORCEMB_" ]; then
        echo " Cleaning $_BUILDMB_"
        rm -rf $_BUILDMB_
    fi
    mkdir -p $_BUILDMB_

    if [ -n "$_SRCMB_" ]; then # if nonzero
        echo "copy $_SRCMB_ to $_BUILDMB_"
        if [ "$(ls -A $_BUILDMB_)" ]; then
            echo " $_BUILDMB_ not empty ... do nothing"
        else
            [ -d $_SRCMB_ ] && cp -rf $_SRCMB_/* $_BUILDMB_
        fi
    fi
}
prepBOOST(){
    BOOST_VER=boost_${BOOST_VERSION//./_}
    BOOST_SRC=$SRC_DIR/$BOOST_VER
    BOOST_DIST_NAME=$BOOST_VER-$TOOLSET-$ADDRESSMODEL-'py'$PYTHONMAJOR$PYTHONMINOR
    BOOST_DIST=$DIST_DIR/$BOOST_DIST_NAME
    BOOST_BUILD=$BUILD_DIR/$BOOST_VER-'py'$PYTHONMAJOR$PYTHONMINOR

    BOOST_ROOT_WIN=${BOOST_ROOT/\/c\//C:\/}
    BOOST_ROOT_WIN=${BOOST_ROOT_WIN/\/d\//D:\/}
    BOOST_ROOT_WIN=${BOOST_ROOT_WIN/\/e\//E:\/}
}
buildBOOST(){
    checkTOOLSET
    prepBOOST
    echo "*** building boost ... $BOOST_VER $BOOST_URL/$BOOST_VERSION/$BOOST_VER'.tar.gz'"
    getWITH_WGET $BOOST_URL/$BOOST_VERSION $BOOST_SRC $BOOST_VER'.tar.gz'

    # $BOOST_BUILD (b2 binary + project-config.jam + bin.v2/ cache) is never
    # touched by getWITH_WGET's CLEAN handling above (that only covers
    # $BOOST_SRC) -- without this, a stale project-config.jam (e.g. an old
    # "using python : ... ;" pointing at a since-deleted/rebuilt venv) lives
    # on forever regardless of --force/CLEAN.
    if [ -n "$CLEAN" ]; then
        rm -rf $BOOST_BUILD
    fi
    if [ ! -d $BOOST_BUILD ]; then
        echo "copying sourcetree into build: $BOOST_BUILD"
        cp -r $BOOST_SRC $BOOST_BUILD
    fi

    pushd $BOOST_BUILD
        echo "Try to build b2 for TOOLSET: $B2TOOLSET"

        if [ "$SYSTEM" == "WIN" ]; then
            if [ ! -f ./b2.exe ]; then
                echo "Building b2.exe for $SYSTEM"
                ./bootstrap.sh  ## works with 1.86.0
                # need to escape the python binary path
                sed -i -s 's/\\/\\\\/g' project-config.jam
                #sed -e s/gcc/mingw/ project-config.jam > project-config.jam
            fi
            B2="./b2.exe"
        elif [ "$SYSTEM" == "UNIX" ]; then
            B2="./b2"

            if [ -f "b2" ]; then
                echo "*** using existing $B2"
            else
                echo "Building b2 for $SYSTEM"
                sh bootstrap.sh
            fi
        fi

        [ $HAVEPYTHON -eq 1 ] && WITHPYTHON='--with-python'

        #"$B2" toolset=$COMPILER --verbose-test test

        #quit
        if [ $SYSTEM == 'WIN' -a $ADDRESSMODEL == '64' ]; then
            EXTRADEFINES='define=BOOST_USE_WINDOWS_H define=MS_WIN64'
            echo "+++++++++++++++++++ :$EXTRADEFINES"

            #linkflags="-L C:\Users\carsten\anaconda311\libs" \
            # venv does not have pyconfig.h so we add the base config to the build system
            export PYTHON_BASE_LIB=` python -c 'import sys; print(sys.base_prefix.replace(r"\\\\",r"\\\\\\\\"))'`
            export CPLUS_INCLUDE_PATH=$PYTHON_BASE_LIB\\include
            echo "Setting extra include to pyconfig for mingw $CPLUS_INCLUDE_PATH"
        else
            PY_PLATFORM=cp$PYTHONMAJOR$PYTHONMINOR
            PY_CONFIG_DIR=/opt/python/$PY_PLATFORM-$PY_PLATFORM/include/python3.$PYTHONMINOR

            if [ -f $PY_CONFIG_DIR/pyconfig.h ]; then
                # special includes for manylinux, since venv does not copy python
                # config on alamlinux docker container
                echo "Setting extra include to pyconfig for manylinux_$PY_PLATFORM-$PY_PLATFORM"
                export CPLUS_INCLUDE_PATH=$PY_CONFIG_DIR
            else
                # Same venv issue as the mingw branch above (venv's own
                # include/ dir has no pyconfig.h) -- sysconfig.get_paths()
                # still reports the venv-local path when run from inside an
                # activated venv, so go straight to sys.base_prefix (the real
                # interpreter install) instead, like the mingw branch does.
                PY_BASE_PREFIX=`"$PYTHONEXE" -c 'import sys; print(sys.base_prefix)'`
                PY_REAL_INCLUDE_DIR="$PY_BASE_PREFIX/include/python$PYTHONMAJOR.$PYTHONMINOR"
                if [ -f "$PY_REAL_INCLUDE_DIR/pyconfig.h" ]; then
                    echo "Setting extra include to pyconfig: $PY_REAL_INCLUDE_DIR"
                    export CPLUS_INCLUDE_PATH=$PY_REAL_INCLUDE_DIR
                fi
            fi
            #python3.7-config --includes --libs
        fi
        echo "*** Building boost in $PWD"
        #/return

        "$B2" \
            toolset=$COMPILER \
            variant=release \
            link=static,shared \
            threading=multi \
            cxxflags='-Wno-strict-aliasing -Wno-deprecated-declarations -Wno-attributes' \
            linkflags="-L $PYTHON_BASE_LIB\libs" \
            address-model=$ADDRESSMODEL $EXTRADEFINES install\
            --platform=msys \
            -j 8 \
            -d 1 \
            -a \
            --prefix=$BOOST_DIST \
            --layout=tagged \
            --debug-configuration \
            $WITHPYTHON
            #address-model=$ADDRESSMODEL $EXTRADEFINES install \
    popd

    if [ -n "$(find $BOOST_DIST/lib -maxdepth 1 -type f -name "libboost_python*" -print -quit)" ]; then
        echo "Writing boost python distribution hint file: $DIST_DIR/.boost-py$PYTHONMAJOR$PYTHONMINOR.dist"
        echo $BOOST_DIST_NAME > $DIST_DIR/.boost-py$PYTHONMAJOR$PYTHONMINOR.dist
        export BOOST_ROOT=$BOOST_DIST
    else
        echo "libboost_python* not found in: $BOOST_DIST/lib"
        echo "Something went wrong."
    fi

}


function prepCASTXMLBIN(){
    CASTXML_VER=castxml
    CASTXML_SRC=$SRC_DIR/$CASTXML_VER
    CASTXML_BUILD=$BUILD_DIR/$CASTXML_VER
    CASTXML_DIST=$DIST_DIR
}


function buildCASTXMLBIN(){
    checkTOOLSET
    prepCASTXMLBIN

    if [ "$SYSTEM" == "WIN" ]; then
        if [ -n "$CLEAN" ]; then
            rm -f $SRC_DIR/castxml-windows.zip
        fi
        getWITH_WGET $CASTXML_BIN_WIN $CASTXML_SRC castxml-windows.zip
        cp -r $CASTXML_SRC/castxml/* $CASTXML_DIST
        CASTXMLBIN=castxml.exe
    elif [ "$SYSTEM" == "MAC" ]; then
        if [ -n "$CLEAN" ]; then
            rm -f $SRC_DIR/$CASTXML_BIN_MAC_NAME
        fi
        getWITH_WGET $CASTXML_BIN_MAC $CASTXML_SRC $CASTXML_BIN_MAC_NAME
        cp -r $CASTXML_SRC/* $CASTXML_DIST
        CASTXMLBIN=castxml
    else
        if [ -n "$CLEAN" ]; then
            rm -f $SRC_DIR/castxml-linux.tar.gz
        fi
        getWITH_WGET $CASTXML_BIN_LINUX $CASTXML_SRC castxml-linux.tar.gz
        cp -r $CASTXML_SRC/* $CASTXML_DIST
        CASTXMLBIN=castxml
    fi

    if "$CASTXML_DIST/bin/$CASTXMLBIN" --version; then
        echo "Binary castxml seems to work"
    else
        echo "Binary castxml does not seems to work. Removing binary installation"
        rm $CASTXML_DIST/bin/*
        rm -rf $CASTXML_DIST/share/castxml
    fi
}


function prepCASTXML(){
    CASTXML_VER=castxmlSRC
    CASTXML_SRC=$SRC_DIR/$CASTXML_VER
    CASTXML_BUILD=$BUILD_DIR/$CASTXML_VER
    CASTXML_DIST=$DIST_DIR
}


function buildCASTXML(){
    prepCASTXML
    echo "Remove old castxml dist"
    if [ "$SYSTEM" == "WIN" ]; then
        rm -f $SRC_DIR/castxml-windows.zip
    elif [ "$SYSTEM" == "MAC" ]; then
        rm -f $SRC_DIR/$CASTXML_BIN_MAC_NAME
    else
        rm -f $SRC_DIR/castxml-linux.tar.gz
    fi
    echo "Remove old castxml src ($CASTXML_SRC) and dist ($CASTXML_DIST) folders"
    rm -rf $CASTXML_SRC
    rm -rf $CASTXML_DIST

    echo "calling castxmlbin"
    buildCASTXMLBIN
}


prepPYGCCXML(){
    PYGCCXML_VER=pygccxml
    PYGCCXML_SRC=$SRC_DIR/$PYGCCXML_VER
    PYGCCXML_BUILD=$BUILD_DIR/$PYGCCXML_VER
    PYGCCXML_DIST=$DIST_DIR/$PYGCCXML_VER

    PYPLUSPLUS_VER=pyplusplus
    PYPLUSPLUS_SRC=$SRC_DIR/$PYPLUSPLUS_VER
    PYPLUSPLUS_BUILD=$BUILD_DIR/$PYPLUSPLUS_VER
    PYPLUSPLUS_DIST=$DIST_DIR/$PYPLUSPLUS_VER

    PYGCCXML_DIST_WIN=${PYGCCXML_DIST/\/c\//C:\\/}
    PYGCCXML_DIST_WIN=${PYGCCXML_DIST_WIN/\/d\//D:\\/}
    PYGCCXML_DIST_WIN=${PYGCCXML_DIST_WIN/\/e\//E:\\/}
}
buildPYGCCXML(){
    checkTOOLSET
    prepPYGCCXML

    getWITH_GIT $PYGCCXML_URL $PYGCCXML_SRC $PYGCCXML_REV
    getWITH_GIT $PYPLUSPLUS_URL $PYPLUSPLUS_SRC $PYPLUSPLUS_REV

    mkBuildDIR $PYGCCXML_BUILD $PYGCCXML_SRC 1
    pushd $PYGCCXML_BUILD
        "$PYTHONEXE" setup.py build
        echo "copy build->dist"
        if [ -n "$CLEAN" ]; then
            rm -rf $PYGCCXML_DIST
        fi

        cp -rf $PYGCCXML_BUILD/build/lib*/pygccxml $PYGCCXML_DIST
        #export PYTHONPATH=$PYTHONPATH:$PYGCCXML_DIST/Lib/site_packages/
        #python setup.py install --prefix=$PYGCCXML_DIST_WIN
    popd

    mkBuildDIR $PYPLUSPLUS_BUILD $PYPLUSPLUS_SRC 1
    pushd $PYPLUSPLUS_BUILD
        "$PYTHONEXE" setup.py build
        echo "copy build->dist"
        if [ -n "$CLEAN" ]; then
            rm -rf $PYPLUSPLUS_DIST
        fi

        pushd $PYPLUSPLUS_BUILD
            # fix slice bug
            sed -i -e 's/m_start = std::max/\/\/m_start = std::max/g' build/lib*/pyplusplus/code_repository/indexing_suite/slice_header.py
            sed -i -e 's/m_stop = std::max/\/\/m_stop = std::max/g' build/lib*/pyplusplus/code_repository/indexing_suite/slice_header.py
            #patch -p1 < $BUILDSCRIPT_HOME/patches/pyplusplus-slice-fix.patch
        popd

        cp -rf $PYPLUSPLUS_BUILD/build/lib*/pyplusplus $PYPLUSPLUS_DIST
        pushd $PYPLUSPLUS_DIST

        popd
        #export PYTHONPATH=$PYTHONPATH:$PYGCCXML_DIST/Lib/site_packages/
        #python setup.py install --prefix=$PYGCCXML_DIST_WIN
    popd
}
prepTRIANGLE(){
    TRIANGLE_VER=triangle
    TRIANGLE_SRC=$SRC_DIR/$TRIANGLE_VER
    TRIANGLE_BUILD=$BUILD_DIR/$TRIANGLE_VER
    TRIANGLE_DIST=$DIST_DIR/lib
}
buildTRIANGLE(){
    echo "############### TRIANGLE ##########################"
    checkTOOLSET
    prepTRIANGLE
    getWITH_WGET $TRIANGLE_URL $TRIANGLE_SRC $TRIANGLE_VER.zip

    rm -rf $TRIANGLE_BUILD
    mkBuildDIR $TRIANGLE_BUILD $TRIANGLE_SRC

    pushd $TRIANGLE_BUILD
        if [ "$SYSTEM" == "WIN" ]; then
            sed -i -e 's/-DLINUX/-DCPU86 -D ANSI_DECLARATORS/g' makefile ;
            patch triangle.c -i $BUILDSCRIPT_HOME/patches/triangle-mingw-win64.patch
        elif [ "$SYSTEM" == "UNIX" ]; then
            echo "skipp for linux"
            #sed -i -e 's/-DLINUX/-DCPU86/g' makefile ;
        elif [ "$SYSTEM" == "MAC" ]; then
            sed -i -e 's/-DLINUX//g' makefile ;
        fi

        if [ "$ADDRESSMODEL" == "64" ]; then
            sed -i -e 's/CC = cc/CC = gcc -fPIC -Wno-old-style-definition -Wno-int-to-pointer-cast -Wno-pointer-to-int-cast /g' makefile;
        else
            sed -i -e 's/CC = cc/CC = gcc/g' makefile;
        fi
        # Add ANSI_DECLARATORS to avoid K&R-style definition mismatches with newer GCC (>=14)
        sed -i -e 's/\(CSWITCHES\s*=.*\)/\1 -DANSI_DECLARATORS/' makefile;

        sed -i -e 's/VOID/int/g' triangle.h;

        make trilibrary
        mkdir -p $TRIANGLE_DIST
        ar cqs $TRIANGLE_DIST/libtriangle.a triangle.o
        mkdir -p $DIST_DIR/include
        cp triangle.h $DIST_DIR/include
    popd
}
prepCPPUNIT(){
    CPPUNIT_VER=cppunit
    CPPUNIT_SRC=$SRC_DIR/$CPPUNIT_VER
    CPPUNIT_BUILD=$BUILD_DIR/$CPPUNIT_VER
    CPPUNIT_DIST=$DIST_DIR
}
buildCPPUNIT(){
    checkTOOLSET
    prepCPPUNIT
    getWITH_SVN $CPPUNIT_URL $CPPUNIT_SRC
    mkBuildDIR $CPPUNIT_BUILD $CPPUNIT_SRC

    pushd $CPPUNIT_SRC
        pushd cppunit
            ./autogen.sh
            ./configure --prefix=$CPPUNIT_DIST
            make -j $PARALLEL_BUILD
            make install

        popd
    popd

}
slotAll(){
    buildBOOST
    buildTRIANGLE
    buildCASTXML
    buildPYGCCXML
}

showHelp(){
    echo "boost | triangle | castxml | castxmlbin | pygccxml | all"
}

# script starts here
if [ -z "$TOOLSET" ]; then
    TOOLSET=none
fi
echo "****** Third party build via bash script for: $@ ******"
echo "env: TOOLSET set to: " $TOOLSET

if [ -n "$BOOST_VERSION" ]; then
    BOOST_VERSION=$BOOST_VERSION
else
    BOOST_VERSION=$BOOST_VERSION_DEFAULT
fi

if [ -n "$GIMLI_PREFIX" ]; then
    GIMLI_PREFIX=`readlink -m $GIMLI_PREFIX`
else
    GIMLI_PREFIX=`pwd`
fi

if [ -z "$PARALLEL_BUILD" ]; then
    PARALLEL_BUILD=1
fi
echo "Installing at " $GIMLI_PREFIX

CMAKE_BUILD_TYPE=Release

# Pre-pass: extract flags before the main dispatch loop so they are set
# regardless of argument order (e.g. --force appearing after the package name)
for arg in $@
do
    case $arg in
    --force|-f)
        echo "*** FORCE rebuild requested: setting CLEAN=1"
        export CLEAN=1;;
    esac
done

for arg in $@
do
    case $arg in
    msvc)
        SetMSVC_TOOLSET;;
    mingw)
        SetMINGW_TOOLSET;;
    --force|-f)
        ;; # already handled in pre-pass above
    all)
        slotAll;;
    help)
        showHelp
        exit;;
    boost)
        buildBOOST;;
    triangle)
        buildTRIANGLE;;
    castxml)
        buildCASTXML;;
    castxmlbin)
        buildCASTXMLBIN;;
    pygccxml)
        buildPYGCCXML;;
    cppunit)
        buildCPPUNIT;;

    *)
        echo "Don't know what to do."
        showHelp;;
    esac
done
