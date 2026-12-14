/* conformational.x: real path of the running executable (Linux /proc) */
#include <unistd.h>
#include <string.h>
void conf_exe_path(char *buf, int *n)
{
  ssize_t len = readlink("/proc/self/exe", buf, (size_t)(*n - 1));
  if (len < 0) len = 0;
  buf[len] = '\0';
  *n = (int)len;
}
