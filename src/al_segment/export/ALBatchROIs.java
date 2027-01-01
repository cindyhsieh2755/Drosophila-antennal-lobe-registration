import ij.gui.*;
import ij.io.*;
import ij.process.*;
import ij.plugin.filter.ThresholdToSelection;
import java.util.*;
import java.util.zip.*;
import java.nio.file.*;
import java.io.*;
import java.awt.Color;

class ALBatchROIs {
 static int W,H,Z;
 static void store(ZipOutputStream out, Roi roi, String entry,String name,Color color,int z,BitSet expected)throws Exception{
  roi.setName(name);roi.setPosition(z);roi.setStrokeColor(color);
  byte[] bytes=RoiEncoder.saveAsByteArray(roi);
  Roi r=new RoiDecoder(bytes,entry+".roi").getRoi();
  if((r instanceof PointRoi ? ((PointRoi)r).getPointPosition(0) : r.getPosition())!=z || !name.equals(r.getName()))throw new IOException(entry+" got "+r.getName()+" z "+r.getPosition()+" expected "+z);
  BitSet actual=new BitSet();
  if(r instanceof PointRoi){
   java.awt.Polygon p=r.getPolygon();actual.set(p.ypoints[0]*W+p.xpoints[0]);
  } else {
   ByteProcessor bp=new ByteProcessor(W,H);bp.setValue(255);bp.fill(r);
   byte[] data=(byte[])bp.getPixels();
   for(int j=0;j<data.length;j++)if(data[j]!=0)actual.set(j);
  }
  if(!expected.equals(actual))throw new IOException("Round-trip failed "+entry);
  out.putNextEntry(new ZipEntry(entry+".roi"));out.write(bytes);out.closeEntry();
 }
 public static void main(String[] args)throws Exception{
  W=Integer.parseInt(args[0]); H=Integer.parseInt(args[1]); Z=Integer.parseInt(args[2]);
  Map<Integer,BitSet> plane=new TreeMap<>();
  byte[] data=Files.readAllBytes(Path.of("labels.raw"));
  for(int i=0;i<data.length;i++){
    int id=data[i]&255;
    if(id>0)plane.computeIfAbsent(id*(Z+1)+i/(W*H)+1,k->new BitSet()).set(i%(W*H));
  }
  try(ZipOutputStream centers=new ZipOutputStream(new FileOutputStream("centroids.zip"));
      ZipOutputStream surfaces=new ZipOutputStream(new FileOutputStream("surfaces.zip"))){
   List<String> rows=Files.readAllLines(Path.of("centroids.csv"));
   for(String row:rows.subList(1,rows.size())){
    String[] f=row.split(",");
    int id=Integer.parseInt(f[0]),z=Integer.parseInt(f[5]),x=Integer.parseInt(f[6]),y=Integer.parseInt(f[7]);
    String name=f[1];Color color=Color.decode(f[8]);
    BitSet expected=new BitSet();expected.set(y*W+x);
    PointRoi point=new PointRoi(x,y);point.setSize(3);point.setCounters(new int[]{z<<8});
    store(centers,point,name,name,color,z,expected);
    for(int j=1;j<=Z;j++){
     BitSet m=plane.get(id*(Z+1)+j);if(m==null)continue;
     ByteProcessor bp=new ByteProcessor(W,H);
     m.stream().forEach(k->bp.set(k,255));
     bp.setThreshold(255,255,ImageProcessor.NO_LUT_UPDATE);
     store(surfaces,new ThresholdToSelection().convert(bp),String.format("%s_Z%03d",name,j),name,color,j,m);
    }
   }
   System.out.println("Verified "+(rows.size()-1)+" centroid points and "+plane.size()+" slice ROIs");
  }
 }
}
