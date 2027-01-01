import ij.*;
import ij.io.FileSaver;
import java.util.*;
import java.nio.file.*;
public class PortableTest {
 public static void main(String[] args)throws Exception{
  Path root=Files.createTempDirectory("test-pair");
  Path mask=Files.createDirectory(root.resolve("my masks")).resolve("brain A.tiff");
  Path raw=Files.createDirectory(root.resolve("unrelated")).resolve("channel_2.tif");
  ImagePlus im=IJ.createImage("example","8-bit black",30,24,5);
  for(int z=1;z<=5;z++){
   byte[] a=(byte[])im.getStack().getPixels(z);
   Arrays.fill(a,2,12,(byte)42);Arrays.fill(a,12,16,(byte)255);
  }
  assert new FileSaver(im).saveAsTiffStack(mask.toString());
  assert new FileSaver(IJ.createImage("raw","16-bit black",30,24,5)).saveAsTiffStack(raw.toString());
  Glomerulus_Editor g=new Glomerulus_Editor();
  g.load(mask,raw,false);
  assert Arrays.equals(g.ids,new int[]{42,255});
  BitSet stroke=new BitSet();stroke.set(11,14);
  byte[] moved=g.transfer(g.plane(1),g.w,stroke,255,-1,true);
  assert moved[13]==42&&(moved[14]&255)==255;
  Path out=g.saveRevision();
  assert Files.exists(out.resolve("labels_brain A.tif"));
  assert Files.readString(out.resolve("centroids_brain A.csv")).contains("255,ID_255");
  try{g.load(mask,mask,false);throw new AssertionError();}catch(java.io.IOException expected){}
  try{g.load(mask,raw,true);throw new AssertionError();}catch(IllegalArgumentException expected){}
  try{g.init(im,IJ.createImage("bad","8-bit black",31,24,5));throw new AssertionError();}catch(IllegalArgumentException expected){}
  Path project=Files.createDirectories(root.resolve("sample/another folder"));
  Path expected=Files.createDirectories(root.resolve("raw images/landmark_glom")).resolve("IS100552_lm_glom.tif");
  Files.copy(raw,expected);
  assert expected.equals(g.suggest(project.resolve("labels_100552.tif"),"100552"));
  System.out.println("Portable pairing and round-trip tests passed.");
 }
}
