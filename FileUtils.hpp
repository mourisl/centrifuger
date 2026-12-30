#ifndef _MOURISL_FILEUTILS_HEADER
#define _MOURISL_FILEUTILS_HEADER

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

#include <string>

// Open and close files, and stop with a message when that fails instead of crashing later
class FileUtils
{
public:
  static FILE *Open(const std::string &fileName, const char *mode)
  {
    FILE *fp = fopen(fileName.c_str(), mode) ;
    if (fp == NULL)
    {
      fprintf(stderr, "ERROR: cannot open %s: %s\n", fileName.c_str(), strerror(errno)) ;
      exit(EXIT_FAILURE) ;
    }
    return fp ;
  }

  // Close a file that was written. A full disk only shows up here.
  static void CloseWritten(FILE *fp, const std::string &fileName)
  {
    bool failed = ferror(fp) ;
    if (fclose(fp) != 0 || failed)
    {
      fprintf(stderr, "ERROR: could not write %s completely. Is the disk full?\n", fileName.c_str()) ;
      exit(EXIT_FAILURE) ;
    }
  }

  // Stop if fileName cannot be written. An existing file is not changed.
  static void CheckWritable(const std::string &fileName)
  {
    FILE *fp = fopen(fileName.c_str(), "r") ;
    bool exists = (fp != NULL) ;
    if (exists)
      fclose(fp) ;
    fclose(Open(fileName, "a")) ;
    if (!exists)
      remove(fileName.c_str()) ;
  }
} ;

#endif
