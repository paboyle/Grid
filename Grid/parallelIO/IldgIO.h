/*************************************************************************************

Grid physics library, www.github.com/paboyle/Grid

Source file: ./lib/parallelIO/IldgIO.h

Copyright (C) 2015, 2026

Author: Peter Boyle <paboyle@ph.ed.ac.uk>
Author: Guido Cossu <guido.cossu@ed.ac.uk>
Author: Gaurav Ray <gaurav.sinharay@swansea.ac.uk>

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 2 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License along
with this program; if not, write to the Free Software Foundation, Inc.,
51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.

See the full license in the file "LICENSE" in the top level distribution
directory
*************************************************************************************/
/*  END LEGAL */

/*! \file IldgIO.h
 *  \brief Defines classes and functions for reading/writing [ILDG](https://hpc.desy.de/ildg) format lattices. 
 *  \details The International %Lattice Data %Grid (ILDG) defines a structured file format
 *           for lattice gauge fields which encapsulates binary and meta data within a single file.
             The binary part of an ILDG-format file is packaged using the LIME library. 
 *           This file contains the `IldgReader` and `IldgWriter` Classes alongside helper functions and classes.
//! \remark The C-Lime library is required for ILDG and Scidac I/O functionality.
 */

#pragma once

#ifdef HAVE_LIME
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <map>

#include <pwd.h>
#include <sys/utsname.h>
#include <unistd.h>

extern "C" {  
#include "lime.h"
}

/// \cond DO_NOT_DOCUMENT
NAMESPACE_BEGIN(Grid);
/// \endcond

#define GRID_FIELD_NORM "FieldNormMetaData"
#define GRID_FIELD_NORM_CALC(FieldNormMetaData_, n2ck) \
0.5*fabs(FieldNormMetaData_.norm2 - n2ck)/(FieldNormMetaData_.norm2 + n2ck)
#define GRID_FIELD_NORM_CHECK(FieldNormMetaData_, n2ck) \
assert(GRID_FIELD_NORM_CALC(FieldNormMetaData_, n2ck) < 1.0e-5);

/*! \name Encode word types as strings
 * @{ */
 template<class word> inline std::string ScidacWordMnemonic(void){ return std::string("unknown"); }
 template<> inline std::string ScidacWordMnemonic<double>  (void){ return std::string("D"); }
 template<> inline std::string ScidacWordMnemonic<float>   (void){ return std::string("F"); }
 template<> inline std::string ScidacWordMnemonic< int32_t>(void){ return std::string("I32_t"); }
 template<> inline std::string ScidacWordMnemonic<uint32_t>(void){ return std::string("U32_t"); }
 template<> inline std::string ScidacWordMnemonic< int64_t>(void){ return std::string("I64_t"); }
 template<> inline std::string ScidacWordMnemonic<uint64_t>(void){ return std::string("U64_t"); }
/*! @} */

/*!
 *  Encode a generic tensor as a string
 *  \param[in] colors 
 *  \param[in] spins
 *  \param[in] typesize
 *  \param[in] datacount
 *  \return stream.str()
 */
 template<class vobj> std::string ScidacRecordTypeString(int &colors, int &spins, int & typesize,int &datacount) { 

   typedef typename getPrecision<vobj>::real_scalar_type stype;

   int _ColourN       = indexRank<ColourIndex,vobj>();
   int _ColourScalar  =  isScalar<ColourIndex,vobj>();
   int _ColourVector  =  isVector<ColourIndex,vobj>();
   int _ColourMatrix  =  isMatrix<ColourIndex,vobj>();

   int _SpinN       = indexRank<SpinIndex,vobj>();
   int _SpinScalar  =  isScalar<SpinIndex,vobj>();
   int _SpinVector  =  isVector<SpinIndex,vobj>();
   int _SpinMatrix  =  isMatrix<SpinIndex,vobj>();

   int _LorentzN       = indexRank<LorentzIndex,vobj>();
   int _LorentzScalar  =  isScalar<LorentzIndex,vobj>();
   int _LorentzVector  =  isVector<LorentzIndex,vobj>();
   int _LorentzMatrix  =  isMatrix<LorentzIndex,vobj>();

   std::stringstream stream;

   stream << "GRID_";
   stream << ScidacWordMnemonic<stype>();

   if ( _LorentzVector )   stream << "_LorentzVector"<<_LorentzN;
   if ( _LorentzMatrix )   stream << "_LorentzMatrix"<<_LorentzN;

   if ( _SpinVector )   stream << "_SpinVector"<<_SpinN;
   if ( _SpinMatrix )   stream << "_SpinMatrix"<<_SpinN;

   if ( _ColourVector )   stream << "_ColourVector"<<_ColourN;
   if ( _ColourMatrix )   stream << "_ColourMatrix"<<_ColourN;

   if ( _ColourScalar && _LorentzScalar && _SpinScalar )   stream << "_Complex";


   typesize = sizeof(typename vobj::scalar_type);

   if ( _ColourMatrix ) typesize*= _ColourN*_ColourN;
   else                 typesize*= _ColourN;

   if ( _SpinMatrix )   typesize*= _SpinN*_SpinN;
   else                 typesize*= _SpinN;

   colors    = _ColourN;
   spins     = _SpinN;
   datacount = _LorentzN;

   return stream.str();
 }
 
 template<class vobj> std::string ScidacRecordTypeString(Lattice<vobj> & lat,int &colors, int &spins, int & typesize,int &datacount) { 
   return ScidacRecordTypeString<vobj>(colors,spins,typesize,datacount);
 };


/*!
 * Helper for preparing Scidac format metadata.
 * \param field Lattice object whose metadata we need
 * \param header Object for holding Grid metadata
 * \param _scidacFile   Scidac Private File structure for holding Scidac metadata
 * \param _scidacRecord Scidac Private Record structure for holding Scidac metadata
 *
 * To generate the metadata:
 */
template<class vobj> void ScidacMetaData(Lattice<vobj> & field,
					  FieldMetaData &header,
					  scidacRecord & _scidacRecord,
					  scidacFile   & _scidacFile) 
 {
   typedef typename getPrecision<vobj>::real_scalar_type stype;

   /// <ol>
   /// <li> Pull Grid's metadata using PrepareMetaData()
   PrepareMetaData(field,header);

   /// <li> Set Scidac Private File structure using scidacFile()
   _scidacFile              = scidacFile(field.Grid());

   /// <li> Set Scidac Private Record structure
   scidacRecord sr;
   sr.datatype   = ScidacRecordTypeString(field,sr.colors,sr.spins,sr.typesize,sr.datacount);
   sr.date       = header.creation_date;
   sr.precision  = ScidacWordMnemonic<stype>();
   sr.recordtype = GRID_IO_FIELD;

   _scidacRecord = sr;
   /// </ol>
 }

  /*! \brief Verify data integrity by comparing Scidac checksums */
 static int scidacChecksumVerify(scidacChecksum &scidacChecksum_,uint32_t scidac_csuma,uint32_t scidac_csumb)
 {
   uint32_t scidac_checksuma = stoull(scidacChecksum_.suma,0,16);
   uint32_t scidac_checksumb = stoull(scidacChecksum_.sumb,0,16);
   std::cout << GridLogMessage << " scidacChecksumVerify computed "<<scidac_csuma<<" expected "<<scidac_checksuma <<std::endl;
   std::cout << GridLogMessage << " scidacChecksumVerify computed "<<scidac_csumb<<" expected "<<scidac_checksumb <<std::endl;
   if ( scidac_csuma !=scidac_checksuma) {
     return 0;
   };
   if ( scidac_csumb !=scidac_checksumb) {
     return 0;
   };
   return 1;
 }

//////////////////////////////////////////////////////////////////////////////////
// Lime, ILDG and Scidac I/O classes
////////////////////////////////////////////////////////////////////////////////////

/*! \brief Read a generic lattice with C-LIME
 *
 *  \note the use of `limeReaderBytes(LimeR)` to get the size of a lime record
 *  \todo format for RNG? Now just binary out instead */
class GridLimeReader : public BinaryIO {
 public:

   FILE       *File;
   LimeReader *LimeR;
   std::string filename;

   /*!\brief  Open the file */
   void open(const std::string &_filename) 
   {
     filename= _filename;
     File = fopen(filename.c_str(), "r");
     if (File == nullptr)
     {
       std::cerr << "cannot open file '" << filename << "'" << std::endl;
       abort();
     }
     LimeR = limeCreateReader(File);
   }
   /*! \brief Close the file */
   void close(void){
     fclose(File);
     //     limeDestroyReader(LimeR);
   }

  /*! \brief Read a generic lattice field and verify checksum 
   *  \param[in] field Lattice object into which data is read
   *  \param[in] record_name "ildg-binary-data" for the binary record per the spec
   *  \param[in] control whether MPI I/O or `std::ifstream` used to read binary data
   *  \remark `PayloadSize` _must_ match `file_bytes`
   *
   *  Two checks are performed:
   *    -# Scidac checksum of `field` is computed and compared to metadata record
   *    -# Norm squared of `field` is computed and compared to metadata record
   */
  template<class vobj>
  void readLimeLatticeBinaryObject(Lattice<vobj> &field,std::string record_name,int control=BINARYIO_LEXICOGRAPHIC|BINARYIO_AGGREGATE)
  {
    typedef typename vobj::scalar_object sobj;
    scidacChecksum scidacChecksum_;
    FieldNormMetaData  FieldNormMetaData_;
    uint32_t nersc_csum,scidac_csuma,scidac_csumb;

    std::string format = getFormatString<vobj>();

    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 

      uint64_t file_bytes =limeReaderBytes(LimeR);

      //      std::cout << GridLogMessage << limeReaderType(LimeR) << " "<< file_bytes <<" bytes "<<std::endl;
      //      std::cout << GridLogMessage<< " readLimeObject seeking "<<  record_name <<" found record :" <<limeReaderType(LimeR) <<std::endl;

      if ( !strncmp(limeReaderType(LimeR), record_name.c_str(),strlen(record_name.c_str()) )  ) {

	//	std::cout << GridLogMessage<< " readLimeLatticeBinaryObject matches ! " <<std::endl;

	uint64_t PayloadSize = sizeof(sobj) * field.Grid()->_gsites;

	//	std::cout << "R sizeof(sobj)= " <<sizeof(sobj)<<std::endl;
	//	std::cout << "R Gsites " <<field.Grid()->_gsites<<std::endl;
	//	std::cout << "R Payload expected " <<PayloadSize<<std::endl;
	//	std::cout << "R file size " <<file_bytes <<std::endl;

	assert(PayloadSize == file_bytes);

	uint64_t offset= ftello(File);
	//	std::cout << " ReadLatticeObject from offset "<<offset << std::endl;
	BinarySimpleMunger<sobj,sobj> munge;
	BinaryIO::readLatticeObject< vobj, sobj >(field, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb,control);
	std::cout << GridLogMessage << "SciDAC checksum A " << std::hex << scidac_csuma << std::dec << std::endl;
	std::cout << GridLogMessage << "SciDAC checksum B " << std::hex << scidac_csumb << std::dec << std::endl;
	/////////////////////////////////////////////
	// Insist checksum is next record
	/////////////////////////////////////////////
	readScidacChecksum(scidacChecksum_,FieldNormMetaData_);
	/////////////////////////////////////////////
	// Verify checksums
	/////////////////////////////////////////////
	if(FieldNormMetaData_.norm2 != 0.0){ 
	  RealD n2ck = norm2(field);
	  std::cout << GridLogMessage << "Field norm: metadata= " << FieldNormMetaData_.norm2 
              << " / field= " << n2ck << " / rdiff= " << GRID_FIELD_NORM_CALC(FieldNormMetaData_,n2ck) << std::endl;
	  GRID_FIELD_NORM_CHECK(FieldNormMetaData_,n2ck);
	}
	assert(scidacChecksumVerify(scidacChecksum_,scidac_csuma,scidac_csumb)==1);

	// find out if next field is a GridFieldNorm
	return;
      }
    }
  }
  /*!
   *  Retrieve checksum and norm metadata by reading the lime records
   *  `SCIDAC_CHECKSUM` and `GRID_FIELD_NORM` respectively. 
   */
  void readScidacChecksum(scidacChecksum     &scidacChecksum_,
			  FieldNormMetaData  &FieldNormMetaData_)
  {
    FieldNormMetaData_.norm2 =0.0;
    std::string scidac_str(SCIDAC_CHECKSUM);
    std::string field_norm_str(GRID_FIELD_NORM);
    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 
      uint64_t nbytes = limeReaderBytes(LimeR);//size of this record (configuration)
      std::vector<char> xmlc(nbytes+1,'\0');
      limeReaderReadData((void *)&xmlc[0], &nbytes, LimeR);    
      std::string xmlstring = std::string(&xmlc[0]);
      XmlReader RD(xmlstring, true, "");
      if ( !strncmp(limeReaderType(LimeR), field_norm_str.c_str(),strlen(field_norm_str.c_str()) )  ) {
	//	std::cout << "FieldNormMetaData "<<xmlstring<<std::endl;
	read(RD,field_norm_str,FieldNormMetaData_);
      }
      if ( !strncmp(limeReaderType(LimeR), scidac_str.c_str(),strlen(scidac_str.c_str()) )  ) {
	//	std::cout << SCIDAC_CHECKSUM << " " <<xmlstring<<std::endl;
	read(RD,std::string("scidacChecksum"),scidacChecksum_);
	return;
      }      
    }
    GRID_ASSERT(0);
  }
  /*! \brief Read a generic serialisable object */
  void readLimeObject(std::string &xmlstring,std::string record_name)
  {
    /// \remark should the `while` loop be a `do while`? can we miss a first record?
    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 

      //      std::cout << GridLogMessage<< " readLimeObject seeking "<< record_name <<" found record :" <<limeReaderType(LimeR) <<std::endl;
      uint64_t nbytes = limeReaderBytes(LimeR);

      if ( !strncmp(limeReaderType(LimeR), record_name.c_str(),strlen(record_name.c_str()) )  ) {

	//	std::cout << GridLogMessage<< " readLimeObject matches ! " << record_name <<std::endl;
	std::vector<char> xmlc(nbytes+1,'\0');
	limeReaderReadData((void *)&xmlc[0], &nbytes, LimeR);    
	//	std::cout << GridLogMessage<< " readLimeObject matches XML " << &xmlc[0] <<std::endl;

	xmlstring = std::string(&xmlc[0]);
	return;
      }

    }  
    GRID_ASSERT(0);
  }
  /*!
   * \brief Read a generic serialisable object,
   *        normally of type Grid::Serializable
   */
  template<class serialisable_object>
  void readLimeObject(serialisable_object &object,std::string object_name,std::string record_name)
  {
    std::string xmlstring;

    readLimeObject(xmlstring, record_name);
    XmlReader RD(xmlstring, true, "");
    read(RD,object_name,object);
  }
};

/*!
 * \brief Write a generic lattice with C-LIME
 */
class GridLimeWriter : public BinaryIO 
{
 public:
   /*! \todo format for RNG? Now just binary out instead 
    *  \todo collective calls or not ? must know if I am the I/O boss */
   FILE       *File;
   LimeWriter *LimeW;
   std::string filename;
   bool        boss_node;
   GridLimeWriter( bool isboss = true) {
     boss_node = isboss;
   }
   void open(const std::string &_filename) { 
     filename= _filename;
     if ( boss_node ) {
       File = fopen(filename.c_str(), "w");
       LimeW = limeCreateWriter(File); GRID_ASSERT(LimeW != NULL );
     }
   }
   /////////////////////////////////////////////
   // Close the file
   /////////////////////////////////////////////
   void close(void) {
     if ( boss_node ) {
       fclose(File);
     }
     //  limeDestroyWriter(LimeW);
   }
  /// \name Lime utility functions
  /// @{

  /// \brief Create the LIME header for a record to be written
  int createLimeRecordHeader(std::string message, int MB, int ME, size_t PayloadSize)
  {
    if ( boss_node ) {
      LimeRecordHeader *h;
      h = limeCreateHeader(MB, ME, const_cast<char *>(message.c_str()), PayloadSize);
      GRID_ASSERT(limeWriteRecordHeader(h, LimeW) >= 0);
      limeDestroyHeader(h);
    }
    return LIME_SUCCESS;
  }
  /// \brief Write an already-constructed XML object
  void writeLimeObject(int MB,int ME,XmlWriter &writer,std::string object_name,std::string record_name)
  {
    if ( boss_node ) {
      std::string xmlstring = writer.docString();

      //    std::cout << "WriteLimeObject" << record_name <<std::endl;
      uint64_t nbytes = xmlstring.size();
      //    std::cout << " xmlstring "<< nbytes<< " " << xmlstring <<std::endl;
      int err;
      LimeRecordHeader *h = limeCreateHeader(MB, ME,const_cast<char *>(record_name.c_str()), nbytes); 
      GRID_ASSERT(h!= NULL);
      
      err=limeWriteRecordHeader(h, LimeW);                    GRID_ASSERT(err>=0);
      err=limeWriteRecordData(&xmlstring[0], &nbytes, LimeW); GRID_ASSERT(err>=0);
      err=limeWriterCloseRecord(LimeW);                       GRID_ASSERT(err>=0);
      limeDestroyHeader(h);
    }
  }
  /// \brief Write a generic serialisable object
  template<class serialisable_object>
  void writeLimeObject(int MB,int ME,serialisable_object &object,std::string object_name,std::string record_name, const unsigned int scientificPrec = 0)
  {
    XmlWriter WR("","");

    if (scientificPrec)
    {
      WR.scientificFormat(true);
      WR.setPrecision(scientificPrec);
    }
    write(WR,object_name,object);
    writeLimeObject(MB, ME, WR, object_name, record_name);
  }
  /*! @} */

  /*!
   * \brief Write a generic lattice field and csum
   *
   *  This routine is _collectively_ called by all nodes
   *  in communicator used by `field.Grid()`
   */
  template<class vobj, class group_name=GroupName::SU, MatrixFormat matrix_fmt=MatrixFormat::FULL, FloatingPointFormat fp_fmt=FloatingPointFormat::IEEE64BIG>
  void writeLimeLatticeBinaryObject(Lattice<vobj> &field,std::string record_name,int control=BINARYIO_LEXICOGRAPHIC|BINARYIO_AGGREGATE)
  {
    /*!
     * \note `FILE` and `iostream` are jointly writing disjoint sequences in the
     * the same file through different file handles (integer units).
     * These are both buffered, so why I think this code is right is as follows.
     * -# write record header to FILE *File, telegraphing the size; flush
     * -# ftello reads the offset from FILE *File. 
     * -# iostream / MPI Open independently seek this offset. Write sequence direct to disk.
     *    Closes iostream and flushes.
     * -# fseek on FILE * to end of this disjoint section.
     * -# Continue writing scidac record.
     */
    GridBase *grid = field.Grid();
    GRID_ASSERT(boss_node == field.Grid()->IsBoss() );

    FieldNormMetaData FNMD; FNMD.norm2 = norm2(field);

    /// - Create a record header with `creatLimeRecordHeader`
    int err;
    uint32_t nersc_csum,scidac_csuma,scidac_csumb;
	  typedef typename GaugeUnMunger<vobj, group_name, matrix_fmt, fp_fmt>::out_type sobj;
    uint64_t PayloadSize = sizeof(sobj) * grid->_gsites;
    if ( boss_node ) {
      createLimeRecordHeader(record_name, 0, 0, PayloadSize);
      fflush(File);
    }
    
    //    std::cout << "W sizeof(sobj)"      <<sizeof(sobj)<<std::endl;
    //    std::cout << "W Gsites "           <<field.Grid()->_gsites<<std::endl;
    //    std::cout << "W Payload expected " <<PayloadSize<<std::endl;

    /// - Check all nodes agree on file position with `grid->Broadcast()`
    uint64_t offset1;
    if ( boss_node ) {
      offset1 = ftello(File);    
    }
    grid->Broadcast(0,(void *)&offset1,sizeof(offset1));

    /// - The above is collective. Write by other means into the binary record
    std::string format = getFormatString<sobj>();

    GaugeUnMunger<vobj, group_name, matrix_fmt, fp_fmt> unmunger;

    BinaryIO::writeLatticeObject<vobj,sobj>(field, filename, unmunger, offset1, format, nersc_csum, scidac_csuma, scidac_csumb, control);

    /// - Wind forward with `fseek` before closing the record
    if ( boss_node ) {
      fseek(File,0,SEEK_END);             
      uint64_t offset2 = ftello(File);     //    std::cout << " now at offset "<<offset2 << std::endl;
      GRID_ASSERT( (offset2-offset1) == PayloadSize);
    }

    /// - Check MPI-2 I/O did what we expect to file

    if ( boss_node ) { 
      err=limeWriterCloseRecord(LimeW);  GRID_ASSERT(err>=0);
    }
    /*! - Write checksum element, propagating forward from the BinaryIO.
     *    Always pair a checksum with a binary object, and close message */
    scidacChecksum checksum;
    std::stringstream streama; streama << std::hex << scidac_csuma;
    std::stringstream streamb; streamb << std::hex << scidac_csumb;
    checksum.suma= streama.str();
    checksum.sumb= streamb.str();
    if ( boss_node ) { 
      writeLimeObject(0,0,FNMD,std::string(GRID_FIELD_NORM),std::string(GRID_FIELD_NORM));
      writeLimeObject(0,1,checksum,std::string("scidacChecksum"),std::string(SCIDAC_CHECKSUM));
    }
  }
};

/*! \brief Write a Scidac lattice */
class ScidacWriter : public GridLimeWriter {
 public:

  ScidacWriter(bool isboss =true ) : GridLimeWriter(isboss)  { };

  template<class SerialisableUserFile>
  void writeScidacFileRecord(GridBase *grid,SerialisableUserFile &_userFile)
  {
    scidacFile    _scidacFile(grid);
    if ( this->boss_node ) {
      writeLimeObject(1,0,_scidacFile,_scidacFile.SerialisableClassName(),std::string(SCIDAC_PRIVATE_FILE_XML));
      writeLimeObject(0,1,_userFile,_userFile.SerialisableClassName(),std::string(SCIDAC_FILE_XML));
    }
  }
  /// \brief Write a generic lattice field in scidac format
  template <class vobj, class userRecord>
  void writeScidacFieldRecord(Lattice<vobj> &field,userRecord _userRecord,
                              const unsigned int recordScientificPrec = 0,
			      int control=BINARYIO_LEXICOGRAPHIC|BINARYIO_AGGREGATE)
  {
    GridBase * grid = field.Grid();

    /// - Fill the Grid header with metadata
    FieldMetaData header;
    scidacRecord  _scidacRecord;
    scidacFile    _scidacFile;

    ScidacMetaData(field,header,_scidacRecord,_scidacFile);

    /*! - Fill the Lime file record by record
     *    starting with `FieldMetaData` and ending with the 
     *    binary data and the checksum 
     * \note The Scidac metadata records are written only by a single MPI rank.
     *       The binary record is written with a collective call. 
     */
    if ( this->boss_node ) {
      writeLimeObject(1,0,header ,std::string("FieldMetaData"),std::string(GRID_FORMAT)); // Open message 
      writeLimeObject(0,0,_userRecord,_userRecord.SerialisableClassName(),std::string(SCIDAC_RECORD_XML), recordScientificPrec);
      writeLimeObject(0,0,_scidacRecord,_scidacRecord.SerialisableClassName(),std::string(SCIDAC_PRIVATE_RECORD_XML));
    }
    writeLimeLatticeBinaryObject<vobj,GroupName::SU,MatrixFormat::FULL>(field,std::string(ILDG_BINARY_DATA),control);
  }
};

/*! \brief Read a Scidac lattice. */
class ScidacReader : public GridLimeReader {
 public:

  /*! Read Scidac file metadata from lime records:
   *         - `SCIDAC_PRIVATE_FILE_XML`
   *         - `SCIDAC_FILE_XML`
   */
   template<class SerialisableUserFile>
   void readScidacFileRecord(GridBase *grid,SerialisableUserFile &_userFile)
   {
     scidacFile    _scidacFile(grid);
     readLimeObject(_scidacFile,_scidacFile.SerialisableClassName(),std::string(SCIDAC_PRIVATE_FILE_XML));
     readLimeObject(_userFile,_userFile.SerialisableClassName(),std::string(SCIDAC_FILE_XML));
   }
  /// \brief Read the Scidac field and field metadata
  template <class vobj, class userRecord>
  void readScidacFieldRecord(Lattice<vobj> &field,userRecord &_userRecord,
			     int control=BINARYIO_LEXICOGRAPHIC|BINARYIO_AGGREGATE) 
  {
    typedef typename vobj::scalar_object sobj;
    GridBase * grid = field.Grid();

    /// - Fill the Grid header
    FieldMetaData header;
    scidacRecord  _scidacRecord;
    scidacFile    _scidacFile;

    /// - Read the Lime file record by record
    readLimeObject(header ,std::string("FieldMetaData"),std::string(GRID_FORMAT)); // Open message 
    readLimeObject(_userRecord,_userRecord.SerialisableClassName(),std::string(SCIDAC_RECORD_XML));
    readLimeObject(_scidacRecord,_scidacRecord.SerialisableClassName(),std::string(SCIDAC_PRIVATE_RECORD_XML));
    readLimeLatticeBinaryObject(field,std::string(ILDG_BINARY_DATA),control);
  }
  /// \brief skip the "ildg-binary-data" record
  void skipPastBinaryRecord(void) {
    std::string rec_name(ILDG_BINARY_DATA);
    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 
      if ( !strncmp(limeReaderType(LimeR), rec_name.c_str(),strlen(rec_name.c_str()) )  ) {
  /*! \remark in principle should do `skipPastObjectRecord(std::string(GRID_FIELD_NORM));`,
   *          but that breaks backwards compatibility with old data */
	skipPastObjectRecord(std::string(SCIDAC_CHECKSUM));
	return;
      }
    }    
  }
  void skipPastObjectRecord(std::string rec_name) {
    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 
      if ( !strncmp(limeReaderType(LimeR), rec_name.c_str(),strlen(rec_name.c_str()) )  ) {
	return;
      }
    }
  }
  void skipScidacFieldRecord() {
    skipPastObjectRecord(std::string(GRID_FORMAT));
    skipPastObjectRecord(std::string(SCIDAC_RECORD_XML));
    skipPastObjectRecord(std::string(SCIDAC_PRIVATE_RECORD_XML));
    skipPastBinaryRecord();
  }
};

/*! \brief Write an ILDG lattice. */
class IldgWriter : public ScidacWriter {
 public:
  
  IldgWriter(bool isboss) : ScidacWriter(isboss) {};

  /// \brief helper function for writing Logical File Name after binary data
  void writeLimeIldgLFN(std::string &LFN)
  {
    if(this->boss_node) {
      uint64_t PayloadSize = LFN.size();
      int err;
      createLimeRecordHeader(ILDG_DATA_LFN, 1, 1, PayloadSize);
      err = limeWriteRecordData(const_cast<char*>(LFN.c_str()), &PayloadSize, LimeW);
      GRID_ASSERT(err >= 0);
      err = limeWriterCloseRecord(LimeW);
      GRID_ASSERT(err >= 0);
    }
  }

/*! Special ILDG operations, gauge configs _only_.
 * Don't require scidac records EXCEPT checksum.
 * Use Grid MetaData object if present.
 * \tparam stats Gauge Implementation and Boundary Conditions
 * \tparam group_name either GroupName::SU or GroupName::Sp
 * \tparam MatrixFormat 
 * \tparam FloatingPointFormat

 * \param[in] Umu LatticeGaugeField to be written to disk
 * \param[in] sequence markov chain position
 * \param[in] LFN Logical File Name (identifier)
 * \param[in] description Collaboration name or some other metadata
 */
  template <class stats = PeriodicGaugeStatistics, class group_name = GroupName::SU, MatrixFormat matrix_fmt = MatrixFormat::FULL, FloatingPointFormat fp_fmt = FloatingPointFormat::IEEE64BIG, class vobj>
  void writeConfiguration(Lattice<vobj> &Umu, int sequence, std::string LFN, std::string description)
  {
    GridBase * grid = Umu.Grid();
    
    /// - catch malformed (wrt group_name) template instantiations at compile-time 
    static_assert( std::is_same_v<group_name, GroupName::SU> || (std::is_same_v<group_name, GroupName::Sp> && Nc%2==0), "IldgWriter supports SU(Nc) and Sp(Nc=2k) lattices. For Sp fields Nc must be even" );

    /// - Fill the Grid header
    FieldMetaData header;
    scidacRecord  _scidacRecord;
    scidacFile    _scidacFile;

    ScidacMetaData(Umu,header,_scidacRecord,_scidacFile);

    stats Stats;
    Stats(Umu,header);
     
    header.ensemble_id    = description;
    header.ensemble_label = description;
    header.sequence_number = sequence;
    header.ildg_lfn = LFN;
    /// - Fill ILDG header data struct
    ildgFormat ildgfmt ;
    const std::string stNC = std::to_string( Nc ) ;

    /// - Use the `group_name` to populate the 'field' element of ildg header
    if constexpr ( is_su<group_name>::value ) {
      std::cout << GridLogMessage << "writing SU(" << stNC << ") field" << std::endl;
      ildgfmt.field = std::string("su"+stNC+"gauge");
    } else if constexpr ( is_sp<group_name>::value ) {
      std::cout << GridLogMessage << "writing Sp(" << stNC << ") field" << std::endl;
      ildgfmt.field = std::string("sp"+stNC+"gauge");
    } else {
      static_assert(1, "Unrecognised group; unable to determine field tag");
    }

    /// - populate 'rows' element of ildg header
    if constexpr( matrix_fmt==MatrixFormat::REDUCED && is_su<group_name>::value ) {
      ildgfmt.rows = Nc-1 ; 
    } else if constexpr( matrix_fmt==MatrixFormat::REDUCED && is_sp<group_name>::value ) {
      ildgfmt.rows = Nc/2 ; 
    } else if constexpr( matrix_fmt==MatrixFormat::FULL ) {
      ildgfmt.rows = Nc;
    } else {
      static_assert(1, "Unknown MatrixFormat specified");
    }

    /// - set fmt string for single/double precision
    if constexpr( fp_fmt == FloatingPointFormat::IEEE32BIG ) {
      header.floating_point = std::string("IEEE32BIG");
      ildgfmt.precision = 32;
    } else if constexpr ( fp_fmt == FloatingPointFormat::IEEE64BIG ) {
      header.floating_point = std::string("IEEE64BIG");
      ildgfmt.precision = 64;
    } else {
      static_assert(1, "Unknown FloatingPointFormat specified");
    }

    ildgfmt.version = 1.2; 
    ildgfmt.lx = header.dimension[0];
    ildgfmt.ly = header.dimension[1];
    ildgfmt.lz = header.dimension[2];
    ildgfmt.lt = header.dimension[3];
    GRID_ASSERT(header.nd==4);
    GRID_ASSERT(header.nd==header.dimension.size());

    /// - Field norm tests
    FieldNormMetaData FieldNormMetaData_;
    FieldNormMetaData_.norm2 = norm2(Umu);

    /// - Fill the USQCD info field
    usqcdInfo info;
    info.version=1.0;
    info.plaq   = header.plaquette;
    info.linktr = header.link_trace;

    /// - Fill the Lime file record by record
    writeLimeObject(1,0,header ,std::string("FieldMetaData"),std::string(GRID_FORMAT)); // Open message 
    writeLimeObject(0,0,FieldNormMetaData_,FieldNormMetaData_.SerialisableClassName(),std::string(GRID_FIELD_NORM));
    writeLimeObject(0,0,_scidacFile,_scidacFile.SerialisableClassName(),std::string(SCIDAC_PRIVATE_FILE_XML));
    writeLimeObject(0,1,info,info.SerialisableClassName(),std::string(SCIDAC_FILE_XML));
    writeLimeObject(1,0,_scidacRecord,_scidacRecord.SerialisableClassName(),std::string(SCIDAC_PRIVATE_RECORD_XML));
    writeLimeObject(0,0,info,info.SerialisableClassName(),std::string(SCIDAC_RECORD_XML));
    writeLimeObject(0,0,ildgfmt,std::string("ildgFormat")   ,std::string(ILDG_FORMAT)); // rec
    writeLimeLatticeBinaryObject<vobj,group_name,matrix_fmt,fp_fmt>(Umu,std::string(ILDG_BINARY_DATA));      // Closes message with checksum
    writeLimeIldgLFN(header.ildg_lfn);                                                 // rec
    //    limeDestroyWriter(LimeW);
  }
};

/*! \brief Read an ILDG lattice. */
class IldgReader : public GridLimeReader {
 public:

  /*!
   * This helper function wraps the logic for choosing
   * the correct munger and intermediate lattice data type
   * when reading a lattice field from disk.
   * This is a runtime choice as Grid has to first read the
   * header of the lattice cfg. Therefore templating this function on
   * FloatingPointFormat etc. does not work. It is a rather
   * cumbersome if statement with 6 branches,
   * but the benefit of organising IldgReader this way is it makes
   * readConfiguration clearer and more readable.
   *
   * \remark as we cannot template this function on the input field type
   *         we declare all the types we could possibly read from,
   *         including the intermediate data types for 
   *         reduced format lattices and single/double precision
   */
  template<bool unique_su, class vobj>
  void readLatticeBinaryObject(Lattice<vobj> &Umu, std::string filename, FloatingPointFormat fp_fmt, MatrixFormat matrix_fmt, bool is_grp_su, bool is_grp_sp, uint64_t &offset, uint32_t &nersc_csum, uint32_t &scidac_csuma, uint32_t &scidac_csumb) 
  {

    typedef typename vobj::scalar_object sobj;
    typedef LorentzColourMatrixF  fobj;
    typedef LorentzColourMatrixD  dobj;
    typedef LorentzColour2x3F     fobjsuR;
    typedef LorentzColour2x3D     dobjsuR;
    typedef LorentzColourNx2NF    fobjspR;
    typedef LorentzColourNx2ND    dobjspR;

    std::string format;
    
    if ( fp_fmt == FloatingPointFormat::IEEE64BIG ) {
      format = std::string("IEEE64BIG");
      if ( is_grp_su && matrix_fmt==MatrixFormat::REDUCED ) {
        GaugeSUmunger<dobjsuR,sobj,unique_su> munge;
        BinaryIO::readLatticeObject<vobj,dobjsuR>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb); 
      } else if ( is_grp_sp && matrix_fmt==MatrixFormat::REDUCED ) {
        GaugeSpmunger<dobjspR,sobj> munge;
        BinaryIO::readLatticeObject<vobj,dobjspR>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb);
      } else {
        GaugeSimpleMunger<dobj,sobj> munge;
        BinaryIO::readLatticeObject<vobj,dobj>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb);
      }
      } else if ( fp_fmt == FloatingPointFormat::IEEE32BIG) {
        format = std::string("IEEE32BIG");
        if ( is_grp_su && matrix_fmt==MatrixFormat::REDUCED ) {
        GaugeSUmunger<fobjsuR,sobj,unique_su> munge;
        BinaryIO::readLatticeObject<vobj,fobjsuR>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb);
      } else if ( is_grp_sp && matrix_fmt==MatrixFormat::REDUCED ) {
        GaugeSpmunger<fobjspR,sobj> munge;
        BinaryIO::readLatticeObject<vobj,fobjspR>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb);
      } else {
        GaugeSimpleMunger<fobj,sobj> munge;
        BinaryIO::readLatticeObject<vobj,fobj>(Umu, filename, munge, offset, format,nersc_csum,scidac_csuma,scidac_csumb);
      }	  
      } else { assert("Unable to determine which readLatticeObject function template to instantiate."); }	

  }

  /*!
   * \brief Read either Grid/SciDAC/ILDG configuration
   * Don't require scidac records EXCEPT checksum
   * Use Grid MetaData object if present.
   * Else use ILDG MetaData object if present.
   * Else use SciDAC MetaData object if present.
   * \tparam stats Gauge implementation/Boundary Conditions
   * \tparam unique_su Choose reconstruction method when reading reduced SU fields
   * \param[in] Umu Lattice object to be read into
   * \param[in] FieldMetaData_ Object to store parsed metadata
   *
   * \remark Loop over all records:
   *           - Order is poorly guaranteed except ILDG header preceeds binary section.
   *           - Run like an event loop.
   *           - Impose trust hierarchy. Grid takes precedence & look for ILDG, and failing that Scidac. 
   *           - Insist on Scidac checksum record.
   *
   *  \remark Older (<1.2) format ildg lattices don't have a `rows` element in their header.
   *  Grid's XML parsing doesn't support optional parameters with default values. 
   *  Rather than rewrite that, we explicitly add the `rows` element with default
   *  value = Nc to the ildg header if it is missing, before passing it to XmlReader.
   */  
  template <class stats = PeriodicGaugeStatistics, bool unique_su = false, class vobj>
  void readConfiguration(Lattice<vobj> &Umu, FieldMetaData &FieldMetaData_) {

    GridBase *grid = Umu.Grid();

    Coordinate dims = Umu.Grid()->FullDimensions();

    GRID_ASSERT(dims.size()==4);

    /// - Metadata holders (ildgFormat etc.)
    ildgFormat     ildgFormat_    ;
    std::string    ildgLFN_       ;
    scidacChecksum scidacChecksum_; 
    usqcdInfo      usqcdInfo_     ;
    FieldNormMetaData FieldNormMetaData_;

    /// - track what we read from file
    int found_ildgFormat    =0;
    int found_ildgLFN       =0;
    int found_scidacChecksum=0;
    int found_usqcdInfo     =0;
    int found_ildgBinary =0;
    int found_FieldMetaData =0;
    int found_FieldNormMetaData =0;
    uint32_t nersc_csum;
    uint32_t scidac_csuma;
    uint32_t scidac_csumb;

    /*!this function also has variables to store information about the lattice that is read
     * from its ildg-format header. if matrix_fmt==MatrixFormat::REDUCED 
     * then Grid will reconstruct the full matrix using the appropriate munger.*/
    bool is_grp_su = false;
    bool is_grp_sp = false;
    MatrixFormat matrix_fmt;
    std::string format;
    FloatingPointFormat fp_fmt;

    while ( limeReaderNextRecord(LimeR) == LIME_SUCCESS ) { 

      uint64_t nbytes = limeReaderBytes(LimeR);//size of this record (configuration)
      
      /// - If not BINARY_DATA read a string and parse
      if ( strncmp(limeReaderType(LimeR), ILDG_BINARY_DATA,strlen(ILDG_BINARY_DATA) )  ) {
	
	// Copy out the string
	std::vector<char> xmlc(nbytes+1,'\0');
	limeReaderReadData((void *)&xmlc[0], &nbytes, LimeR);    
	//	std::cout << GridLogMessage<< "Non binary record :" <<limeReaderType(LimeR) <<std::endl; //<<"\n"<<(&xmlc[0])<<std::endl;

	/// - ILDG format record
	std::string xmlstring(&xmlc[0]);
	if ( !strncmp(limeReaderType(LimeR), ILDG_FORMAT,strlen(ILDG_FORMAT)) ) { 

	  pugi::xml_document doc;
	  doc.load_string(xmlstring.c_str());

	  if(doc.child("ildgFormat").child("rows")) {
	    std::string rows = doc.child("ildgFormat").child("rows").child_value();
	    std::cout << GridLogMessage << "<rows/> element present = " << rows << ". So this lattice might be ildg 1.2 compliant." << std::endl;
	  } else {
	    std::cout << GridLogMessage << "<rows/> element not present - adding it after <field>." << std::endl;
	    pugi::xml_node ildgfmt = doc.child("ildgFormat");
	    const std::string stNC = std::to_string(Nc);
	    ildgfmt.insert_child_after("rows", ildgfmt.child("field")).text().set(stNC.c_str());

	    /// - write result back into xmlstring
	    std::ostringstream ss;
	    doc.save(ss);
	    xmlstring = ss.str();
	  }

	  XmlReader RD(xmlstring, true, "");
	  read(RD,"ildgFormat",ildgFormat_);

	  if ( ildgFormat_.precision == 64 ) { fp_fmt = FloatingPointFormat::IEEE64BIG; }
	  if ( ildgFormat_.precision == 32 ) { fp_fmt = FloatingPointFormat::IEEE32BIG; }

	  /// - set vars to tell Grid if it needs to reconstruct the full field.
	  std::cout << GridLogMessage << "ildgFormat_.rows is " << ildgFormat_.rows << std::endl;
	  matrix_fmt = (ildgFormat_.rows < Nc) ? MatrixFormat::REDUCED : MatrixFormat::FULL;
	  if( !strncmp(ildgFormat_.field.c_str(),"su",2) ) { is_grp_su = true; }
	  if( !strncmp(ildgFormat_.field.c_str(),"sp",2) ) { is_grp_sp = true; }
	  /// - check if field element corresponds to either su or sp
	  assert( is_grp_su || is_grp_sp );
    
	  /// - check rows and Nc are related in the way we expect for each gauge group.
	  if (matrix_fmt==MatrixFormat::REDUCED && is_grp_su) {
	    assert( ildgFormat_.rows == Nc-1 );
	  }
	  if (matrix_fmt==MatrixFormat::REDUCED && is_grp_sp) {
	    assert( ildgFormat_.rows == Nc/2 );
	  }
	  if (matrix_fmt==MatrixFormat::FULL) {
	    assert( ildgFormat_.rows == Nc );
	  }

	  GRID_ASSERT( ildgFormat_.lx == dims[0]);
	  GRID_ASSERT( ildgFormat_.ly == dims[1]);
	  GRID_ASSERT( ildgFormat_.lz == dims[2]);
	  GRID_ASSERT( ildgFormat_.lt == dims[3]);

	  found_ildgFormat = 1;
	}

	if ( !strncmp(limeReaderType(LimeR), ILDG_DATA_LFN,strlen(ILDG_DATA_LFN)) ) {
	  FieldMetaData_.ildg_lfn = xmlstring;
	  found_ildgLFN = 1;
	}

	if ( !strncmp(limeReaderType(LimeR), GRID_FORMAT,strlen(ILDG_FORMAT)) ) { 

	  XmlReader RD(xmlstring, true, "");
	  read(RD,"FieldMetaData",FieldMetaData_);

	  format = FieldMetaData_.floating_point;

	  GRID_ASSERT(FieldMetaData_.dimension[0] == dims[0]);
	  GRID_ASSERT(FieldMetaData_.dimension[1] == dims[1]);
	  GRID_ASSERT(FieldMetaData_.dimension[2] == dims[2]);
	  GRID_ASSERT(FieldMetaData_.dimension[3] == dims[3]);

	  found_FieldMetaData = 1;
	}

	if ( !strncmp(limeReaderType(LimeR), SCIDAC_RECORD_XML,strlen(SCIDAC_RECORD_XML)) ) { 
	  // is it a USQCD info field
	  if ( xmlstring.find(std::string("usqcdInfo")) != std::string::npos ) { 
	    //	    std::cout << GridLogMessage<<"...found a usqcdInfo field"<<std::endl;
	    XmlReader RD(xmlstring, true, "");
	    read(RD,"usqcdInfo",usqcdInfo_);
	    found_usqcdInfo = 1;
	  }
	}

	if ( !strncmp(limeReaderType(LimeR), SCIDAC_CHECKSUM,strlen(SCIDAC_CHECKSUM)) ) { 
	  XmlReader RD(xmlstring, true, "");
	  read(RD,"scidacChecksum",scidacChecksum_);
	  found_scidacChecksum = 1;
	}

	if ( !strncmp(limeReaderType(LimeR), GRID_FIELD_NORM,strlen(GRID_FIELD_NORM)) ) { 
	  XmlReader RD(xmlstring, true, "");
	  read(RD,GRID_FIELD_NORM,FieldNormMetaData_);
	  found_FieldNormMetaData = 1;
	}

      } else {  
	/////////////////////////////////
	// Binary data
	/////////////////////////////////
	//	std::cout << GridLogMessage << "ILDG Binary record found : "  ILDG_BINARY_DATA << std::endl;

	uint64_t offset= ftello(File);

	readLatticeBinaryObject<unique_su>(Umu, filename, fp_fmt, matrix_fmt, is_grp_su, is_grp_sp, offset, nersc_csum, scidac_csuma, scidac_csumb); 

	found_ildgBinary = 1;
      }

    }

    /*!
     * - Minimally must find binary segment and checksum
     *   Since this is an ILDG reader require ILDG format */
    GRID_ASSERT(found_ildgLFN);
    GRID_ASSERT(found_ildgBinary);
    GRID_ASSERT(found_ildgFormat);
    GRID_ASSERT(found_scidacChecksum);

    /// - Must find something with the lattice dimensions
    GRID_ASSERT(found_FieldMetaData||found_ildgFormat);

    if ( found_FieldMetaData ) {

      std::cout << GridLogMessage<<"Grid MetaData record found: configuration was probably written by Grid ! Yay ! "<<std::endl;

    } else { 

      GRID_ASSERT(found_ildgFormat);
      const std::string stNC = std::to_string( Nc ) ;
      GRID_ASSERT ( ildgFormat_.field == std::string("su"+stNC+"gauge") );

      /// - Populate Grid metadata as best we can

      std::ostringstream vers; vers << ildgFormat_.version;
      FieldMetaData_.hdr_version = vers.str();
      FieldMetaData_.data_type = std::string("4D_SU"+stNC+"_GAUGE_"+stNC+"x"+stNC);

      FieldMetaData_.nd=4;
      FieldMetaData_.dimension.resize(4);

      FieldMetaData_.dimension[0] = ildgFormat_.lx ;
      FieldMetaData_.dimension[1] = ildgFormat_.ly ;
      FieldMetaData_.dimension[2] = ildgFormat_.lz ;
      FieldMetaData_.dimension[3] = ildgFormat_.lt ;

      if ( found_usqcdInfo ) { 
	FieldMetaData_.plaquette = usqcdInfo_.plaq;
	FieldMetaData_.link_trace= usqcdInfo_.linktr;
	std::cout << GridLogMessage <<"This configuration was probably written by USQCD "<<std::endl;
	std::cout << GridLogMessage <<"USQCD xml record Plaquette : "<<FieldMetaData_.plaquette<<std::endl;
	std::cout << GridLogMessage <<"USQCD xml record LinkTrace : "<<FieldMetaData_.link_trace<<std::endl;
      } else { 
	FieldMetaData_.plaquette = 0.0;
	FieldMetaData_.link_trace= 0.0;
	std::cout << GridLogWarning << "This configuration is unsafe with no plaquette records that can verify it !!! "<<std::endl;
      }
    }

    /// - Really really want to mandate a scidac checksum
    if ( found_FieldNormMetaData ) { 
      RealD nn = norm2(Umu);
      GRID_FIELD_NORM_CHECK(FieldNormMetaData_,nn);
      std::cout << GridLogMessage<<"FieldNormMetaData matches " << std::endl;
    }  else { 
      std::cout << GridLogWarning<<"FieldNormMetaData not found. " << std::endl;
    }
    if ( found_scidacChecksum ) {
      FieldMetaData_.scidac_checksuma = stoull(scidacChecksum_.suma,0,16);
      FieldMetaData_.scidac_checksumb = stoull(scidacChecksum_.sumb,0,16);
      scidacChecksumVerify(scidacChecksum_,scidac_csuma,scidac_csumb);
      GRID_ASSERT( scidac_csuma ==FieldMetaData_.scidac_checksuma);
      GRID_ASSERT( scidac_csumb ==FieldMetaData_.scidac_checksumb);
      std::cout << GridLogMessage<<"SciDAC checksums match " << std::endl;
    } else { 
      std::cout << GridLogWarning<<"SciDAC checksums not found. This is unsafe. " << std::endl;
      GRID_ASSERT(0); // Can I insist always checksum ?
    }

    if ( found_FieldMetaData || found_usqcdInfo ) {
      FieldMetaData checker;
      stats Stats;
      Stats(Umu,checker);
      GRID_ASSERT(fabs(checker.plaquette  - FieldMetaData_.plaquette )<1.0e-5);
      GRID_ASSERT(fabs(checker.link_trace - FieldMetaData_.link_trace)<1.0e-5);
      std::cout << GridLogMessage<<"Plaquette and link trace match " << std::endl;
    }
  }
 };

/// \cond DO_NOT_DOCUMENT
NAMESPACE_END(Grid);
/// \endcond

//HAVE_LIME
#endif
